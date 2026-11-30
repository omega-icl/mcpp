// =============================================================================
// DAG_doxygen_map.cpp
// The example of the documentation of ffunc.hpp on mc::FFMAP: the 2-norm as a
// map -- a class with the members that mc::FFMAP asks for -- which becomes an
// external operation with its bounds, relaxations and derivatives without an
// operation class of its own.
//
// Build (assuming MC++ headers are on the include path):
//   g++ -std=c++17 -O2 -I<path-to-mc++> -o DAG_doxygen_map DAG_doxygen_map.cpp
//       (with the libraries of ffextern.hpp: armadillo, lapack, blas)
// =============================================================================

#include <cmath>
#include <iostream>
#include "interval.hpp"
#include "ffmap.hpp"

typedef mc::Interval I;

// The 2-norm of n operands, as a map
class Norm2
{
  size_t _n, _uid;
  // Expression tree of the map itself, for its polyhedral image with
  // auxiliary variables
  mc::FFGraph _dag;
  std::vector<mc::FFVar> _varin, _varout;
  void _tree()
    {
      _varin = _dag.add_vars( _n );
      _varout.resize( 1 );
      eval( _varin.data(), _varout.data() );
    }

public:
  // Options that mc::FFMAP reads: whether differentiation inserts the
  // directional derivative and the adjoint in place of the Jacobian
  struct Options { bool TANGENT = false, ADJOINT = false; } options;

  explicit Norm2( size_t const n )
    : _n( n ), _uid( mc::ffhome_uid() ) { _tree(); }
  // A DAG holds a copy of the map: same content, same stamp
  Norm2( Norm2 const& other )
    : _n( other._n ), _uid( other._uid ), options( other.options ) { _tree(); }

  // Sizes, stamp of the content, name of the operation
  size_t nvar() const { return _n; }    // operands
  size_t nout() const { return 1; }     // results
  size_t nwei() const { return 0; }     // parameters held by the object
  size_t uid()  const { return _uid; }
  static std::string tag() { return "NORM2"; }
  // Variables of the expression tree of the map
  std::vector<mc::FFVar> const& varin() const { return _varin; }

  // Evaluation in the arithmetics of MC++
  template< typename U >
  void eval( U const* x, U* y ) const
    {
      U s = mc::Op<U>::sqr( x[0] );
      for( size_t i=1; i<_n; ++i ) s += mc::Op<U>::sqr( x[i] );
      y[0] = mc::Op<U>::sqrt( s );
    }
  // Polyhedral image with auxiliary variables: that of its expression tree
  void eval( mc::PolVar<I> const* x, mc::PolVar<I>* y )
    {
      std::vector<mc::PolVar<I>> vx( x, x+_n ), vy( 1 );
      _dag.eval( _varout, vy, _varin, vx );
      y[0] = vy[0];
    }
  // Backward propagation of interval bounds: none here
  bool reval( I* x, I* y ) const { return true; }

  // Jacobian (row-major), directional derivative and adjoint, in the same
  // arithmetics; the values in y if given
  template< typename U >
  void grad( U const* x, U* J, U* y = nullptr ) const
    {
      U r; eval( x, &r ); if( y ) y[0] = r;
      for( size_t i=0; i<_n; ++i ) J[i] = x[i] / r;
    }
  template< typename U >
  void tang( U const* x, U const* dx, U* dy, U* y = nullptr ) const
    {
      U r; eval( x, &r ); if( y ) y[0] = r;
      dy[0] = x[0] * dx[0] / r;
      for( size_t i=1; i<_n; ++i ) dy[0] += x[i] * dx[i] / r;
    }
  template< typename U >
  void adj( U const* x, U const* ay, U* ax, U* y = nullptr ) const
    {
      U r; eval( x, &r ); if( y ) y[0] = r;
      for( size_t i=0; i<_n; ++i ) ax[i] = ay[0] * x[i] / r;
    }
};

// The operation: nothing to write
typedef mc::FFMAP<I,Norm2> FFnorm2;

int main()
{
  int nfail = 0;
  auto check = [&nfail]( char const* what, bool const ok )
    { std::cout << ( ok? "  PASS  ": "  FAIL  " ) << what << std::endl; if( !ok ) ++nfail; };

  mc::FFGraph DAG;
  std::vector<mc::FFVar> X = DAG.add_vars( 3 );
  Norm2 norm( 3 );
  FFnorm2 Op;
  mc::FFVar F = Op( X, &norm )[0] * X[0];       // ||x|| x0

  // values, bounds and relaxations
  std::vector<double> x = { 1., -2., 2. }, f( 1 );
  DAG.eval( {F}, f, X, x );
  check( "value", std::fabs( f[0] - 3. ) < 1e-14 );
  std::vector<I> IX = { I(0.5,1.5), I(-2.5,-1.5), I(1.5,2.5) }, IF( 1 );
  DAG.eval( {F}, IF, X, IX );
  check( "interval bounds", mc::Op<I>::l(IF[0]) <= 3. && 3. <= mc::Op<I>::u(IF[0]) );
  std::vector<mc::McCormick<I>> MX( 3 ), MF( 1 );
  for( unsigned i=0; i<3; ++i ) MX[i] = mc::McCormick<I>( IX[i], x[i] ).sub( 3, i );
  DAG.eval( {F}, MF, X, MX );
  check( "McCormick relaxations", MF[0].cv() <= 3.+1e-12 && 3. <= MF[0].cc()+1e-12 );
  mc::PolImg<I> IMG;
  std::vector<mc::PolVar<I>> PX, PF( 1 );
  for( unsigned i=0; i<3; ++i ) PX.push_back( mc::PolVar<I>( &IMG, X[i], IX[i] ) );
  DAG.eval( {F}, PF, X, PX );
  IMG.generate_cuts( PF );
  check( "polyhedral relaxation, from the McCormick relaxations of the map", IMG.Cuts().size() > 0 );
  // the relaxations of the operation are those of mc::FFEXTERN: here a
  // polyhedral image of the map itself, with auxiliary variables
  Op.options.RELAX = { FFnorm2::Options::AUX };
  mc::PolImg<I> IMG2;
  std::vector<mc::PolVar<I>> PX2, PF2( 1 );
  for( unsigned i=0; i<3; ++i ) PX2.push_back( mc::PolVar<I>( &IMG2, X[i], IX[i] ) );
  DAG.eval( {F}, PF2, X, PX2 );
  IMG2.generate_cuts( PF2 );
  check( "polyhedral relaxation, through the map with auxiliary variables", IMG2.Cuts().size() > IMG.Cuts().size() );

  // derivatives: the Jacobian operation, then the tangent and adjoint ones
  std::vector<double> const g = { 3.+1./3., -2./3., 2./3. };   // ||x|| + x0^2/||x||, x0 x1/||x||, x0 x2/||x||
  auto gradient = [&]( bool const backward )
    {
      std::vector<mc::FFVar> G = backward? DAG.BAD( {F}, X ): DAG.FAD( {F}, X );
      std::vector<double> d( 3 );
      DAG.eval( G, d, X, x );
      std::string ops;
      for( auto const& op : DAG.subgraph( G ).l_op )
        if( op->type >= mc::FFOp::EXTERN ){ std::string const n = op->name(); ops += n.substr( 0, n.find('[') ) + " "; }
      double err = 0.;
      for( unsigned i=0; i<3; ++i ) err = std::max( err, std::fabs( d[i] - g[i] ) );
      return std::make_pair( err, ops );
    };
  auto dF = gradient( false ), dB = gradient( true );
  std::cout << "  operations: " << dF.second << "| " << dB.second << std::endl;
  check( "forward and backward derivatives, by the Jacobian of the map", dF.first < 1e-14 && dB.first < 1e-14 );
  Op.map().options.TANGENT = Op.map().options.ADJOINT = true;
  dF = gradient( false ), dB = gradient( true );
  std::cout << "  operations: " << dF.second << "| " << dB.second << std::endl;
  check( "by its directional derivative and its adjoint", dF.first < 1e-14 && dB.first < 1e-14 );

  // the map has one home in the DAG: a copy, shared by the operations on it
  mc::FFVar H = FFnorm2()( X, &norm )[0];
  check( "one operation for the same map and operands", H == Op( X, &norm )[0] && &Op.map() != &norm );

  std::cout << ( nfail? "FAILED": "ALL PASS" ) << std::endl;
  return nfail;
}
