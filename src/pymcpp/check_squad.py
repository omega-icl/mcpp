# Checks of the Python binding of mc::SQuad, the reformulation of sparse polynomials as quadratic
# forms in a vector of monomials: SQuad on polynomials in indexed variables (SPoly) and FFQuad on
# polynomials in DAG variables (FFPoly).
#  - the quadratic forms reproduce the polynomials, and the auxiliary forms are zero
#  - the options belong to the object and are copied with it
#  - processing orders, reduction constraints, positive semi-definite cuts, Chebyshev basis
#  - parameters (set_parameter): variables treated like coefficients. The monomials of the
#    quadratic forms are those obtained with numbers in place of the parameters, and a polynomial
#    is the sum of its quadratic forms multiplied by their parameter monomials (ParFct)
# The optimization of the quadratic forms is in CANON (SQuadOpt, FFQuadOpt), which derives from
# these classes.
#
# Usage: python3 check_squad.py
# Exits with the number of failed checks.

import random, sys

import pymcpp as pymc
print( "pymcpp:", pymc.__file__ )

nfail = 0

def check( ok, what ):
  global nfail
  print( "  PASS  " if ok else "  FAIL  ", what )
  nfail += not ok

def refused( f, exc=RuntimeError, disp=False ):
  try:
    f()
  except exc as e:
    if disp: print( "        ", e )
    return True
  return False

def size( pol ):
  # largest coefficient of a polynomial
  return max( [ abs( c ) for c in pol.coefmon.values() ], default=0. )

def polynomials( X ):
  return [ ( X[0] + X[1]*X[1] - 2*X[2] )**3,
           X[0]*X[1]*X[2] - X[1]*X[2]*X[3] - X[0]*X[2]*X[3],
           X[0]**4*X[3] + ( X[1]*X[2] )**2 - X[3] ]

def setopt( SQ, cfg ):
  O = SQ.options
  O.BASIS = O.MONOM
  O.ORDER = O.INC if cfg else O.DEC
  O.REDUC = bool( cfg )
  O.DISPLEN = 9 if cfg else 7

def test( QUAD, POLY, kind ):
  print( "\n===", QUAD.__name__, "on", POLY.__name__ )
  if kind == "DAG":
    DAG = pymc.FFGraph()
    V = [ pymc.FFVar( DAG, "x" + str(i) ) for i in range(6) ]
    X = [ POLY( v ) for v in V ]
    key = V
  else:
    X = [ POLY( i ) for i in range(6) ]
    key = list( range(6) )
  X, XP = X[:4], X[4:]       # the last two variables are parameters in the checks further down
  key, keypar = key[:4], key[4:]
  P = polynomials( X )

  # Options of an object
  A = QUAD(); B = QUAD()
  setopt( A, 1 )
  check( B.options.ORDER == B.options.DEC and not B.options.REDUC and B.options.DISPLEN == 5,
         "options of an environment unchanged by those of another" )
  C = QUAD( A )
  check( C.options.ORDER == C.options.INC and C.options.REDUC and C.options.DISPLEN == 9,
         "options copied with the environment" )
  C.options.ORDER = C.options.DEC
  check( A.options.ORDER == A.options.INC, "the copy has options of its own" )
  O = QUAD.Options( A.options ); O.CHKTOL = 1e-7; O.PREPROC = False; O.DISPLEN = 3
  B.options = O
  check( B.options.CHKTOL == 1e-7 and not B.options.PREPROC
         and B.options.DISPLEN == 3 and B.options.ORDER == B.options.INC and A.options.CHKTOL == 1e-10,
         "options assigned as a whole" )
  B.options.reset()
  check( B.options.ORDER == B.options.DEC and B.options.PREPROC, "options reset" )
  check( not hasattr( B, "optimize" ) and not hasattr( B.options, "MIPFIXEDBASIS" ),
         "no optimization and no solver options in this class" )

  # Quadratization in both configurations
  out = []
  for cfg in ( 0, 1 ):
    SQ = QUAD(); setopt( SQ, cfg )
    err = SQ.process( P, CHECK=True )
    mon, fct, red = SQ.SetMon, SQ.MatFct, SQ.MatRed
    out.append( ( len( mon ), len( fct ), len( red ) ) )
    print( "        configuration %d: %d monomials, %d quadratic forms, %d auxiliary forms, discrepancy %.1e" % ( ( cfg, ) + out[-1] + ( err, ) ) )
    check( err < 1e-10 and len( fct ) == len( P ), "configuration %d: quadratic forms reproduce the polynomials (check in C++)" % cfg )
    dfct = max( size( SQ.poly( f ) - p ) for f, p in zip( fct, P ) )
    dred = max( [ size( SQ.poly( f ) ) for f in red ], default=0. )
    check( dfct < 1e-10 and dred < 1e-10, "configuration %d: forms expanded with poly match the polynomials, auxiliary forms expand to zero" % cfg )
    check( all( m1 in mon and m2 in mon for f in fct + red for ( m1, m2 ) in f ) and mon[0].tord == 0 and len( str( SQ ) ) > 0,
           "configuration %d: forms written in the monomials of SetMon; display" % cfg )
    check( SQ.check( P ) < 1e-10, "configuration %d: check" % cfg )
  check( out[0] != out[1], "the two configurations give different quadratizations" )

  # One polynomial at a time, copy, erase, reset
  SQ = QUAD(); setopt( SQ, 0 )
  for p in P: SQ.process( p, BASIS=SQ.options.MONOM )
  check( len( SQ.MatFct ) == 3 and SQ.check( P ) < 1e-10, "polynomials processed one at a time: %d monomials, forms reproduce the polynomials" % len( SQ.SetMon ) )
  C = QUAD( SQ )
  check( len( C.SetMon ) == len( SQ.SetMon ) and C.check( P ) < 1e-10 and size( C.poly( C.MatFct[1] ) - P[1] ) < 1e-10, "copy holds the quadratic forms" )
  C.erase_fct( 1 )
  check( len( C.MatFct ) == 2 and len( SQ.MatFct ) == 3 and size( C.poly( C.MatFct[1] ) - P[2] ) < 1e-10, "form erased in the copy only" )
  check( refused( lambda: C.erase_fct( 5 ), IndexError ), "erasing a form that does not exist refused" )
  other = list( ( X[0]**9 ).coefmon )[0]   # the monomial x0^9
  check( refused( lambda: C.poly( { ( C.SetMon[0], other ): 1. } ), ValueError, True ),
         "form with a monomial that is not in SetMon refused" )
  C.reset()
  check( len( C.SetMon ) == 0 and len( C.MatFct ) == 0 and len( SQ.MatFct ) == 3, "reset" )

  # Positive semi-definite cuts: quadratic forms that are non-negative
  SQ.tighten()
  psd = SQ.MatPSD
  random.seed( 1 )
  low = 0.
  for t in range( 50 ):
    at = { k: random.uniform( -2., 2. ) for k in key }
    low = min( [ low ] + [ SQ.poly( f ).eval( at ) for f in psd ] )
  check( len( psd ) > 0 and low > -1e-9, "%d positive semi-definite cuts, non-negative at random points" % len( psd ) )

  # Monomial basis: the square of a sum of monomials whose exponents are all even is left out, their products
  # being non-negative; Chebyshev basis: every square is kept
  evensum = lambda f: all( c > 0 and m1.gcexp() % 2 == 0 and m2.gcexp() % 2 == 0 for ( m1, m2 ), c in f.items() )
  PT = [ X[0]**4 + X[1]**4 + X[2]**4 + (X[0]*X[1])**2 - (X[1]*X[2])**2 + 2*(X[0]*X[2])**2 ]
  counts = {}
  for basis in ( "MONOM", "CHEB" ):
    PB = [ POLY( p ) for p in PT ]
    for p in PB: p.convert( getattr( POLY.options, basis ) )
    for three in ( False, True ):
      ST = QUAD(); ST.options.BASIS = getattr( ST.options, basis )
      ST.process( PB, BASIS=ST.options.BASIS )
      ST.tighten( three )
      counts[basis,three] = ( len( ST.MatPSD ), sum( evensum( f ) for f in ST.MatPSD ) )
  check( counts["MONOM",False][1] == 0 and counts["MONOM",True][1] == 0 and 0 < counts["MONOM",False][0] < counts["MONOM",True][0],
         "monomial basis: %d cuts on pairs and %d with triplets, none the square of a sum of even monomials"
         % ( counts["MONOM",False][0], counts["MONOM",True][0] ) )
  check( counts["CHEB",False][0] > counts["MONOM",False][0] and counts["CHEB",True][0] > counts["MONOM",True][0],
         "Chebyshev basis: %d cuts on pairs and %d with triplets, every square kept"
         % ( counts["CHEB",False][0], counts["CHEB",True][0] ) )

  # Chebyshev basis: polynomials built in that basis in the MC++ module
  POLY.options.BASIS = POLY.options.CHEB
  XC = [ POLY( k ) for k in key ]
  PC = [ ( XC[0] + XC[1]*XC[1] - 2*XC[2] )**3, XC[0]*XC[1]*XC[2] - XC[1]*XC[2]*XC[3] ]
  SC = QUAD(); setopt( SC, 0 ); SC.options.BASIS = SC.options.CHEB
  err = SC.process( PC, CHECK=True )
  POLY.options.BASIS = POLY.options.MONOM
  check( err < 1e-10 and len( SC.MatFct ) == 2, "Chebyshev basis: quadratic forms reproduce the polynomials (%.1e)" % err )

  # A polynomial is processed in its own basis unless one is given: those built in the monomial basis by an
  # environment in the Chebyshev basis, and the other way round -- with the other basis as the default by then
  for pol, env, name in ( ( P, "CHEB", "monomial" ), ( PC, "MONOM", "Chebyshev" ) ):
    POLY.options.BASIS = getattr( POLY.options, env )
    SB = QUAD(); setopt( SB, 0 ); SB.options.BASIS = getattr( SB.options, env )
    err = SB.process( pol, CHECK=True )
    forms = [ SB.poly( f ) for f in SB.MatFct ]
    inenv = all( q.basis == int( SB.options.BASIS ) for q in forms )
    diff = max( size( q.convert( p.basis ) - p ) for q, p in zip( forms, pol ) )
    check( err < 1e-10 and SB.check( pol ) < 1e-10 and inenv and diff < 1e-10,
           "polynomials built in the %s basis, environment in the other: forms in the basis of the environment, which reproduce the polynomials (%.1e)" % ( name, diff ) )
    check( POLY.options.BASIS == getattr( POLY.options, env ), "... and the default basis of the polynomials is left as it was" )
  POLY.options.BASIS = POLY.options.MONOM

  # Parameters: variables treated like coefficients
  def polpar( p, q ):
    x, y, z = X[:3]
    return [ p*x*y*z - 1. + 2.*x*x*y, x*x*y - z, p*p*q*x*y*y + q*x*x*x - 3.*p*x + p*q, x + p*y - 3. ]
  def mismatch( SQ, pol ):
    # largest coefficient of pol[i] - sum of its quadratic forms multiplied by their parameter monomials
    R = [ POLY( 0. ) for q in pol ]
    for ( ipol, parmon ), f in zip( SQ.ParFct, SQ.MatFct ): R[ipol] = R[ipol] + POLY( parmon, 1. ) * SQ.poly( f )
    return max( size( r - q ) for r, q in zip( R, pol ) )
  PP, PN = polpar( XP[0], XP[1] ), polpar( 1.5, 0.7 )
  for cfg in ( 0, 1 ):
    SQP, SQN, SQV = QUAD(), QUAD(), QUAD()
    for SQ in ( SQP, SQN, SQV ): setopt( SQ, cfg )
    SQP.set_parameter( keypar )
    err = SQP.process( PP, CHECK=True ); SQN.process( PN ); SQV.process( PP )
    pos = [ ipol for ipol, parmon in SQP.ParFct ]
    check( err < 1e-10 and SQP.nFct == 4 and len( SQP.MatFct ) == len( pos ) == 9 and pos == sorted( pos ) and set( pos ) == { 0, 1, 2, 3 }
           and len( SQP.SetPar ) == 2,
           "parameters, configuration %d: %d quadratic forms for %d polynomials, which reproduce the terms of each parameter monomial"
           % ( cfg, len( SQP.MatFct ), SQP.nFct ) )
    check( mismatch( SQP, PP ) < 1e-10 and SQP.check( PP ) < 1e-10,
           "parameters, configuration %d: each polynomial is the sum of its quadratic forms multiplied by their parameter monomials" % cfg )
    check( [ str( m ) for m in SQP.SetMon ] == [ str( m ) for m in SQN.SetMon ] and len( SQP.MatRed ) == len( SQN.MatRed )
           and len( SQP.SetMon ) < len( SQV.SetMon ),
           "parameters, configuration %d: %d monomials, those obtained with numbers in place of the parameters (%d with the parameters as variables)"
           % ( cfg, len( SQP.SetMon ), len( SQV.SetMon ) ) )
    if cfg: continue
    check( "multiplied by" in str( SQP ) and "2 Parameters" in str( SQP ), "parameters: display" )
    C = QUAD( SQP ); C.erase_fct( 1 )
    check( len( C.MatFct ) == 8 and C.nFct == 3 and [ ipol for ipol, parmon in C.ParFct ] == [ 0, 0, 1, 1, 1, 1, 2, 2 ]
           and len( SQP.MatFct ) == 9 and mismatch( C, [ PP[0], PP[2], PP[3] ] ) < 1e-10 and refused( lambda: C.erase_fct( 3 ), IndexError ),
           "parameters: copy; the quadratic forms of a polynomial erased in the copy, the polynomials after it move up" )
    SQP.reset()
    check( len( SQP.MatFct ) == len( SQP.ParFct ) == 0 and len( SQP.SetPar ) == 2, "parameters: kept by reset" )
    SQP.set_parameter(); SQP.process( PN )
    check( len( SQP.SetPar ) == 0 and [ ( ipol, parmon.tord ) for ipol, parmon in SQP.ParFct ] == [ ( i, 0 ) for i in range( 4 ) ]
           and mismatch( SQP, PN ) < 1e-10, "without parameters: one quadratic form per polynomial, at its position" )

test( pymc.SQuad,  pymc.SPoly,  "index" )
test( pymc.FFQuad, pymc.FFPoly, "DAG" )

print( "\n%d check(s) failed" % nfail if nfail else "\nall checks passed" )
sys.exit( nfail )
