// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

/*!
\page page_POLYHEDRAL Polyhedral Arithmetic for Factorable Functions
\author Beno&icirc;t Chachuat

Consider the image set \f$\Gamma:\{{\bf g}({\bf x}) \,\mid\, {\bf x}^{\rm
L}\leq{\bf x}\leq{\bf x}^{\rm U}\} \subseteq \mathbb R^m\f$, where
\f$g_j:\mathbb{R}^n\to\mathbb R, j=1,\ldots,m\f$, are factorable, potentially
nonconvex functions. The classes mc::PolImg and mc::PolVar implement an
arithmetic for the construction of a polyedral enclosure \f$\Gamma\f$ of the set
\f$\overline{\Gamma}\f$ in the form: \f{align*} \overline{\Gamma} := \left\{
{\bf G} {\bf v}\; \middle|\; \begin{array}{l} {\bf A} {\bf v} \;=\; {\bf
0}\\ {\bf B} {\bf v} \;\leq\; {\bf 0}\\ {\bf v}^{\rm L}\leq{\bf v}\leq{\bf
v}^{\rm U} \end{array} \right\} \supseteq \Gamma\, , \f} where the variable
vector \f${\bf v}\f$ contains the original variable vector \f${\bf x}\f$, as
recovered by using the projection matrix \f${\bf G}\f$.

These classes build upon the DAG classes mc::FFGraph and mc::FFVar. Both are
templated in the interval type used to bound the nonlinearity of the function,
By default, mc::PolImg and mc::PolVar can be used with the non-verified interval
type mc::Interval of MC++. For reliability, however, it is recommended to use
verified interval arithmetic such as <A
href="http://www.ti3.tu-harburg.de/Software/PROFILEnglisch.html">PROFIL</A>
(header file <tt>mcprofil.hpp</tt>) or <A
href="http://www.math.uni-wuppertal.de/~xsc/software/filib.html">FILIB++</A>
(header file <tt>mcfilib.hpp</tt>). Note that the implementation in mc::PolImg
and mc::PolVar is <a>not verified</a> in the sense that rounding errors are not
accounted for in the polyhedral cuts.


\section sec_POLIMG_THEOR What is the theory behind polyhedral relaxations?

The basic procedure follows three steps: (i) decompose the factorable functions
\f$g_j\f$ into atom operations, both unary and binary operations, by introducing
auxiliary variables and extra constraints (lifting); (ii) generate convex
enclosures for the nonlinear operations, including products, divisions and
outer-compositions with nonlinear univariates such as exp, log, sin, cos,
<I>etc</I>; and (iii) outer-approximate the nonlinear parts of the convex
enclosures using supporting hyperplanes at finitely many points. Each step is
detailed further below.

- <B>Step 1. Decomposition/Lifting</B>
\f{align*}
\Gamma:\{{\bf g}({\bf x}) \,\mid\, {\bf x}^{\rm L}\leq{\bf x}\leq {\bf x}^{\rm
U}\} & \xrightarrow{\displaystyle\text{decomp.}} && \overline{\Gamma} := \left\{
{\bf G} {\bf v}\; \middle|\; \begin{array}{l} {\bf A} {\bf v} \;=\; {\bf
0}\\ v_k = v_iv_j,\ \forall (i,j,k)\in\mathcal{B}\\ v_k =
\frac{v_i}{v_j},\ \forall (i,j,k)\in\mathcal{F}\\ v_k = \varphi(v_i),\ \forall
(i,k)\in\mathcal{U}\\ {\bf v}^{\rm L}\leq{\bf v}\leq {\bf v}^{\rm U} \end{array}
\right\} \f} The advantage of this decomposition, which may be applied to any
factorable function, is that it accounts for common subexpressions, thus enables
tighter relaxations. Its main drawback, on the other hand, is that it may
introduce a large number of auxiliary variables and constraints.

- <B>Step 2. Relaxation</B>
  - The bilinear terms \f$v_k = v_iv_j\f$, \f$v_i^{\rm L}\leq v_i\leq v_i^{\rm
U}\f$, \f$v_j^{\rm L}\leq v_j\leq v_j^{\rm U}\f$, can be replaced by their
polyhedral envelopes as \f{align*} v_k=v_iv_j \quad
\xrightarrow{\displaystyle\text{relax.}}\quad \left\{\begin{array}{l}
v_k \geq v_i^{\rm L}v_j+v_j^{\rm L}v_i-v_i^{\rm L}v_j^{\rm L}\\
v_k \geq v_i^{\rm U}v_j+v_j^{\rm U}v_i-v_i^{\rm U}v_j^{\rm U}\\
v_k \leq v_i^{\rm U}v_j+v_j^{\rm L}v_i-v_i^{\rm U}v_j^{\rm L}\\
v_k \leq v_i^{\rm L}v_j+v_j^{\rm U}v_i-v_i^{\rm L}v_j^{\rm U}
\end{array}\right.
\f}
  - The fractional terms \f$v_k = \frac{v_i}{v_j}\f$, \f$v_i^{\rm L}\leq v_i\leq
v_i^{\rm U}\f$, \f$v_j^{\rm L}\leq v_j\leq v_j^{\rm U}\f$, \f$0\notin[v_j^{\rm
L},v_j^{\rm U}]\f$, can be rewritten as bilinear terms \f$v_i = v_jv_k\f$ and
relaxed as indicated above, with the following bounds for the variables
\f$v_k\f$: \f{align*} \min\left\{\frac{v_j^{\rm L}}{v_k^{\rm L}}, \frac{v_j^{\rm
L}}{v_k^{\rm U}}, \frac{v_j^{\rm U}}{v_k^{\rm L}}, \frac{v_j^{\rm U}}{v_k^{\rm
U}}\right\} =: v_k^{\rm L} \leq v_k \leq v_k^{\rm U} :=
\max\left\{\frac{v_j^{\rm L}}{v_k^{\rm L}}, \frac{v_j^{\rm L}}{v_k^{\rm U}},
\frac{v_j^{\rm U}}{v_k^{\rm L}}, \frac{v_j^{\rm U}}{v_k^{\rm U}}\right\} \f}
Note that, although straightforward, this approach of dealing with fractional
terms does not generally yield the convex/concave envelopes (which turn out to
be quite complicated nonlinear expressions -- see \ref sec_POLIMG_REFS). \n
  - The univariate terms \f$v_k = \varphi(v_i)\f$, \f$v_i^{\rm L}\leq v_i\leq
v_i^{\rm U}\f$, are relaxed differently depending on whether the function
\f$\varphi\f$ is convex, concave, convexo-concave, etc., on \f$[v_i^{\rm
L},v_i^{\rm U}]\f$. \f{align*}
\text{convex case:} & \quad v_k=\varphi(v_i) \quad
\xrightarrow{\displaystyle\text{relax}} \quad \left\{\begin{array}{l} v_k \geq
\varphi(v_i)\\ v_k \leq \varphi(v_i^{\rm L}) + \frac{\varphi(v_i^{\rm
U})-\varphi(v_i^{\rm L})}{v_i^{\rm U}-v_i^{\rm L}}(v_i-v_i^{\rm L})
\end{array}\right.\\
\text{concave case:} & \quad v_k=\varphi(v_i) \quad
\xrightarrow{\displaystyle\text{relax}} \quad \left\{\begin{array}{l} v_k \geq
\varphi(v_i^{\rm L}) + \frac{\varphi(v_i^{\rm U})-\varphi(v_i^{\rm L})}{v_i^{\rm
U}-v_i^{\rm L}}(v_i-v_i^{\rm L})\\ v_k \leq \varphi(v_i) \end{array}\right.\\
\text{convexo-concave case:} & \quad v_k=\varphi(v_i) \quad
\xrightarrow{\displaystyle\text{relax}} \quad \left\{\begin{array}{l} v_k \geq
\left\{\begin{array}{ll}
\varphi(v_i), & \text{if $v_i\leq v_{\rm m}^{\rm cv}$}\\
\varphi(v_i^{\rm U}) + \frac{\varphi(v_i^{\rm U})-\varphi(v_{\rm m}^{\rm cv})}{v_i^{\rm U}-v_{\rm m}^{\rm cv}}(v_i-v_i^{\rm U}), & \text{otherwise}
\end{array}\right.\\
v_k \leq \left\{\begin{array}{ll}
\varphi(v_i), & \text{if $v_i\geq v_{\rm m}^{\rm cc}$}\\
\varphi(v_i^{\rm L}) + \frac{\varphi(v_i^{\rm L})-\varphi(v_{\rm m}^{\rm cc})}{v_i^{\rm L}-v_{\rm m}^{\rm cc}}(v_i-v_i^{\rm L}), & \text{otherwise}
\end{array}\right.
\end{array}\right.\\
& \quad \text{with:}\;v_{\rm m}^{\rm cv},v_{\rm m}^{\rm cc}\in[v_i^{\rm L},v_i^{\rm U}]:\;\varphi'(v_{\rm m}^{\rm cv}) =
\textstyle\frac{\varphi(v_i^{\rm U})-\varphi(v_{\rm m}^{\rm cv})}{v_i^{\rm U}-v_{\rm m}^{\rm cv}} \text{ and } \varphi'(v_{\rm m}^{\rm cc}) =
\textstyle\frac{\varphi(v_i^{\rm L})-\varphi(v_{\rm m}^{\rm cc})}{v_i^{\rm L}-v_{\rm m}^{\rm cc}} \f} \image html exm_uni.png

- <B>Step 3. Polyhedral Outer-Approximation</B>\n
Every convex, nonlinear univariate constraint generated in Step 2 is
outer-approximated by constructing supporting cuts at a number of well-chosen
points. Although the resulting polyhedral relaxations are inherently weaker than
the nonlinear relaxations, LP solvers are currently more robust and faster than
NLP solvers.\n An iterative scheme (a.k.a. sandwich algorithm) can be applied
that adds linearization points in such a way that the maximum distance
\f$\delta^{\rm max}\f$ between the nonlinear constraint and its polyhedral
approximation decreases as the inverse of the square of the number \f$n\f$ of
linearization points; that is, \f$\delta^{\rm max}\propto \frac{1}{n^2}\f$. This
algorithm proceeds as follows:
  -# Construct cuts at both interval end-points \f$v_i^{\rm L}\f$ and
\f$v_i^{\rm U}\f$
  -# <B>REPEAT</B>
    - Identify an interval \f$[v_i^\ell,v_i^{\ell+1}]\f$ with maximum
outer-approximation error \f$\delta_{\rm max}\f$
    - Subdivide \f$[v_i^\ell,v_i^{\ell+1}]\f$ at a suitably chosen point
\f$v_i^{\rm new}\f$
    .
    <B>UNTIL</B> \f$\delta_{\rm max} < \varepsilon^{\rm tol}\f$
  .
  In particular, several strategies have been proposed for selecting a new
linearization point \f$v_i^{\rm new}\f$. The <I>interval bisection rule</I> and
the <I>maximum error rule</I> are depicted below.

\image html  OAcvx_strategy.png


\section sec_POLIMG_COMP How to generate a polyhedral relaxation of a factorable
function?

For illustration, suppose that we want to compute a polyhedral enclosure for the
image set of function: \f[
{\bf g}(x) := \left(\begin{array}{c}
\log(x_1)+x^2_2 \\
\sin(x_1)-\cos(x_2) \\
\end{array} \right) \qquad \text{with} \qquad
x \in [1,5]\times [2,6].
\f]

For simplicity, the underlying interval bounds are propagated using the default
interval type mc::Interval, the required header files are:

\code
#include "interval.hpp"
typedef mc::Interval I;

#include "polimage.hpp"
typedef mc::PolImg<I> PI;
typedef mc::PolVar<I> PV;
\endcode

First, the DAG of the vector function \f${\bf g}\f$ is defined:
\code
  mc::FFGraph DAG;
  mc::FFVar X[2]; X[0].set( &DAG ); X[1].set( &DAG );
  mc::FFVar F[2]; F[0] = log(X[0])+pow(X[1],2); F[1] = sin(X[0])-cos(X[1]);
  std::cout << DAG;
\endcode

The following output is displayed, including the auxiliary variables created
during the DAG decomposition of the factorable functions: \verbatim DAG
VARIABLES: X0    => { Z1 Z4 } X1    => { Z0 Z3 }

  DAG INTERMEDIATES:
    Z0    <=  SQR( X1 )       => { Z2 }
    Z1    <=  LOG( X0 )       => { Z2 }
    Z2    <=  Z0 + Z1         => { }
    Z3    <=  COS( X1 )       => { Z5 }
    Z4    <=  SIN( X0 )       => { Z5 }
    Z5    <=  Z4 - Z3         => { }
\endverbatim

Next, the polyhedral relaxation environment is created and the main variables
are initialized: \code mc::PolImg<I> Env; I IX[2] = { I(1,5), I(2,6) };
  mc::PolVar<I> PX[2]; PX[0].set( &Env, X[0], IX[0] ); PX[1].set( &Env, X[1],
IX[1] ); \endcode

Then, the polyhedral relaxation of the image set is initialized by propagating
bounds for the lifted variables through the DAG: \code mc::PolVar<I> PF[2];
DAG.eval( 2, F, PF, 2, X, PX ); std::cout << Env; \endcode

This produces the following output, where no cuts have been generated to define
the polyhedral enclosure yet: \verbatim VARIABLES: X0	 in [  1.00000e+00
:  5.00000e+00 ]	 (DAG: X0) X1	 in [  2.00000e+00 :  6.00000e+00 ]
(DAG: X1) X2	 in [  4.00000e+00 :  3.60000e+01 ]	 (DAG: Z0) X3	 in [
0.00000e+00 :  1.60944e+00 ]	 (DAG: Z1) X4	 in [  4.00000e+00
:  3.76094e+01 ]	 (DAG: Z2) X6	 in [ -1.00000e+00 :  9.60170e-01 ]
(DAG: Z3) X5	 in [ -1.00000e+00 :  1.00000e+00 ]	 (DAG: Z4) X7	 in [
-1.96017e+00 :  2.00000e+00 ]	 (DAG: Z5)

NO AUXILIARY

NO BILINEAR OR FRACTIONAL TERM

NO CUT
\endverbatim

Finally, polyhedral cuts are generated and displayed as follows:
\code
  Env.generate_cuts( 2, PF );
  std::cout << Env;
\endcode

\verbatim
VARIABLES:
  X0	 in [  1.00000e+00 :  5.00000e+00 ]	 (DAG: X0)
  X1	 in [  2.00000e+00 :  6.00000e+00 ]	 (DAG: X1)
  X2	 in [  4.00000e+00 :  3.60000e+01 ]	 (DAG: Z0)
  X3	 in [  0.00000e+00 :  1.60944e+00 ]	 (DAG: Z1)
  X4	 in [  4.00000e+00 :  3.76094e+01 ]	 (DAG: Z2)
  X6	 in [ -1.00000e+00 :  9.60170e-01 ]	 (DAG: Z3)
  X5	 in [ -1.00000e+00 :  1.00000e+00 ]	 (DAG: Z4)
  X7	 in [ -1.96017e+00 :  2.00000e+00 ]	 (DAG: Z5)

NO AUXILIARY

NO BILINEAR OR FRACTIONAL TERM

CUTS:
  + 1.00000e+00X2 + 1.00000e+00X3 - 1.00000e+00X4 = -0.00000e+00
  + 1.00000e+00X5 - 1.00000e+00X6 - 1.00000e+00X7 = -0.00000e+00
  + 4.00000e+00X3 - 1.60944e+00X0 >= -1.60944e+00
  + 1.00000e+00X0 - 1.00000e+00X3 >= 1.00000e+00
  + 1.00000e+00X0 - 5.00000e+00X3 >= -3.04719e+00
  + 1.00000e+00X0 - 2.75054e+00X3 >= -3.24492e-02
  + 1.00000e+00X0 - 1.80361e+00X3 >= 7.39860e-01
  + 1.00000e+00X0 - 3.81983e+00X3 >= -1.29953e+00
  + 4.00000e+00X2 - 3.20000e+01X1 <= -4.80000e+01
  + 1.00000e+00X5 - 5.40302e-01X0 <= 3.01169e-01
  + 1.00000e+00X5 + 0.00000e+00X0 <= 1.00000e+00
  + 1.00000e+00X5 - 2.73845e-01X0 <= 6.07581e-01
  + 1.00000e+00X5 - 4.08535e-01X0 <= 4.42948e-01
  + 1.00000e+00X5 - 1.37362e-01X0 <= 7.93681e-01
  + 1.00000e+00X5 + 0.00000e+00X0 <= 1.00000e+00
  + 1.00000e+00X5 + 6.31638e-01X0 <= 2.19927e+00
  + 1.00000e+00X5 + 3.22022e-01X0 <= 1.55814e+00
  + 1.00000e+00X5 + 4.79346e-01X0 <= 1.87021e+00
  + 1.00000e+00X5 + 1.61734e-01X0 <= 1.26716e+00
  + 1.00000e+00X6 - 3.44637e-01X1 <= -1.10542e+00
  + 1.00000e+00X6 - 2.79415e-01X1 <= -7.16323e-01
  + 1.00000e+00X2 - 4.00000e+00X1 >= -4.00000e+00
  + 1.00000e+00X2 - 1.20000e+01X1 >= -3.60000e+01
  + 1.00000e+00X2 - 8.00000e+00X1 >= -1.60000e+01
  + 1.00000e+00X2 - 6.00000e+00X1 >= -9.00000e+00
  + 1.00000e+00X2 - 1.00000e+01X1 >= -2.50000e+01
  + 1.00000e+00X5 + 5.35701e-01X0 >= 1.37717e+00
  + 1.00000e+00X5 + 0.00000e+00X0 >= -1.00000e+00
  + 1.00000e+00X5 + 2.71443e-01X0 >= 2.42071e-01
  + 1.00000e+00X5 + 4.04992e-01X0 >= 8.25290e-01
  + 1.00000e+00X5 + 1.36150e-01X0 >= -3.67693e-01
  + 1.00000e+00X5 + 0.00000e+00X0 >= -1.00000e+00
  + 1.00000e+00X5 - 2.83662e-01X0 >= -2.37724e+00
  + 1.00000e+00X5 - 1.42321e-01X0 >= -1.68082e+00
  + 1.00000e+00X5 - 2.13178e-01X0 >= -2.02739e+00
  + 1.00000e+00X5 - 7.12210e-02X0 >= -1.33816e+00
  + 1.00000e+00X6 + 9.09297e-01X1 >= 1.40245e+00
  + 1.00000e+00X6 + 0.00000e+00X1 >= -1.00000e+00
  + 1.00000e+00X6 + 4.78987e-01X1 >= 3.87705e-01
  + 1.00000e+00X6 + 7.05713e-01X1 >= 9.55690e-01
  + 1.00000e+00X6 + 2.41998e-01X1 >= -2.69168e-01
  + 1.00000e+00X6 + 0.00000e+00X1 >= -1.00000e+00
  + 1.00000e+00X6 - 8.07940e-01X1 >= -3.88747e+00
  + 1.00000e+00X6 - 4.18937e-01X1 >= -2.40524e+00
  + 1.00000e+00X6 - 6.19996e-01X1 >= -3.14699e+00
  + 1.00000e+00X6 - 2.11107e-01X1 >= -1.68558e+00
\endverbatim

By default, the cuts in the polyhedral relaxation of a convex univariate terms
are generated according to the <I>maximum error rule</I> (see above), and a
maximum of 5 cuts are generated for each nonlinear constraint. The cut
generation is also controlled by the absolute and relative tolerances on the
maximum outer-approximation error, which are both set to \f$10^{-3}\f$ by
default. All these default values can be altered as explained below in the
section \ref sec_POLIMG_OPT below.

All the cuts can be retreived by using the function mc::PolImg::Cuts, which
returns a set of cuts as defined in the class mc::PolCuts.


\section sec_POLIMG_OPT What are the options in computing a polyhedral
relaxation?

All the options are defined in the structure mc::PolImg::Options, and the
default values can be altered via the public static member mc::PolImg::options;
for example:

\code
  Env.options.AGGREG_LQ = false;
  Env.options.SANDWICH_MAXCUT = 7;
\endcode


\section sec_POLIMG_ERR What errors may be encoutered in computing a polyhedral
relaxation?

Errors are managed based on the exception handling mechanism of the C++
language. Each time an error is encountered, an instance of the class
mc::PolImg::Exceptions is thrown, which contains the type of error. Additional
exceptions may be sent by the template argument class in propagating the bounds
through the DAG, as well as by the DAG class itself. It is the responsibility of
a user to test whether an exception was thrown, and then make the appropriate
changes. Should an exception be thrown and not caught by the calling program,
execution will abort.

\section sec_POLIMG_REFS References

- Neumaier, A., <A href="https://doi.org/10.1017/S0962492904000194">Complete
search in continuous global optimization and constraint satisfaction</A>,
<I>Acta Numerica</I>, <B>13</B>(3):271-369, 2004.
- Tawarmalani, M., and N.V. Sahinidis, <A
href="http://dx.doi.org/10.1007/s10107-003-0467-6">Global optimization of
mixed-integer nonlinear programs: A theoretical and computational study</A>,
<I>Mathematical Programming</I>, <B>99</B>(3):563-591, 2004.
- Smith, E.M.B, and C.C. Pantelides, <A
href="http://dx.doi.org/10.1016/S0098-1354(98)00286-5">A symbolic
reformulation/spatial branch-and-bound algorithm for the global optimisation of
nonconvex MINLPs</A>, <I>Computers & Chemical Engineering</I>,
<B>23</B>(4-5):457-478, 1999.
.
*/

/*
TODO:
- Semilinear relaxation of terms that are neither convex nor concave? (e.g.,
pow(x,3)) ==> OK
- Account for multiple occurence of variables ==> OK
- Enable DC-decomposition of bilinear terms (e.g. lists of product/division
terms) ==> OK
- Fix bug in DC scaling ==> OK
- Implement alternative piecewise relaxation approaches ==> OK
- Add all remaining univariate terms (trigo, min/max) ==> OK
- Distinguish between binary and integer variables?
- Enable external operations
*/

#ifndef MC__POLIMAGE_H
#define MC__POLIMAGE_H

#include <assert.h>

#include <exception>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory_resource>
#include <queue>

#include "ffunc.hpp"
#include "mcop.hpp"

#undef MC__POLIMG_DEBUG
#undef MC__POLIMG_DEBUG_CUTS
// #undef  MC__POLIMG_PWMCCORMICK_1D

namespace mc
{

template <class T>
class PolImg;
template <class T>
class PolLQExpr;
template <class T>
class PolCut;
template <class T>
struct lt_PolVar;

//! @brief C++ class for defining polytopic image variables
////////////////////////////////////////////////////////////////////////
//! mc::PolVar is a C++ class for defining polytopic image variables.
//! The template parameter corresponds to the type used to propagate
//! variable range.
////////////////////////////////////////////////////////////////////////
template <class T>
class PolVar
////////////////////////////////////////////////////////////////////////
{
  friend class PolImg<T>;
  friend struct lt_PolVar<T>;

  template <class U>
  friend PolVar<U> operator+(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator+(const PolVar<U>&, const double);
  template <class U>
  friend PolVar<U> operator-(const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator-(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator*(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator*(const PolVar<U>&, const double);
  template <class U>
  friend PolVar<U> operator/(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator/(const double, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator^(const PolVar<U>&, const PolVar<U>&);

  template <class U>
  friend PolVar<U> inv(const PolVar<U>&);
  template <class U>
  friend PolVar<U> exp(const PolVar<U>&);
  template <class U>
  friend PolVar<U> log(const PolVar<U>&);
  template <class U>
  friend PolVar<U> xlog(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sqrt(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sqr(const PolVar<U>&);
  template <class U>
  friend PolVar<U> pow(const PolVar<U>&, const int);
  template <class U>
  friend PolVar<U> pow(const PolVar<U>&, const double);
  template <class U>
  friend PolVar<U> cheb(const PolVar<U>&, const unsigned);
  template <class U>
  friend PolVar<U> prod(const unsigned, const PolVar<U>*);
  template <class U>
  friend PolVar<U> cos(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sin(const PolVar<U>&);
  template <class U>
  friend PolVar<U> tan(const PolVar<U>&);
  template <class U>
  friend PolVar<U> acos(const PolVar<U>&);
  template <class U>
  friend PolVar<U> asin(const PolVar<U>&);
  template <class U>
  friend PolVar<U> atan(const PolVar<U>&);
  template <class U>
  friend PolVar<U> cosh(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sinh(const PolVar<U>&);
  template <class U>
  friend PolVar<U> tanh(const PolVar<U>&);
  template <class U>
  friend PolVar<U> fabs(const PolVar<U>&);
  template <class U>
  friend PolVar<U> erf(const PolVar<U>&);
  template <class U>
  friend PolVar<U> fstep(const PolVar<U>&);
  template <class U>
  friend PolVar<U> max(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> min(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> lmtd(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> rlmtd(const PolVar<U>&, const PolVar<U>&);

 public:
  /**
   *  @{
   */
  //! @brief Enumeration type for variables in factorable program
  enum TYPE
  {
    VARCONT = 0,  //!< DAG continuous variable
    VARINT,       //!< DAG integer variable
    AUXCONT,      //!< Auxiliary continuous variable
    AUXINT,       //!< Auxiliary integer variable
    AUXCST        //!< Auxiliary constant
  };
  //! @brief Typedef for variable identifier in factorable program
  typedef std::pair<TYPE, unsigned> t_idVar;

  //! @brief Default name for continuous variables in DAG
  static std::string VARCONTNAME;
  //! @brief Default name for integer variables in DAG
  static std::string VARINTNAME;
  //! @brief Default name for continuous auxiliaries in DAG
  static std::string AUXCONTNAME;
  //! @brief Default name for integer auxiliaries in DAG
  static std::string AUXINTNAME;
  //! @brief Default name for auxiliary constants in DAG
  static std::string AUXCSTNAME;

  //! @brief Return string with variable name for identifier <a>id</a>
  std::string
  name() const
  {  // Use DAG variable name if user-defined
    if (_var && !_var->name(true).empty()) return _var->name(true);
    // Otherwise create default name
    std::ostringstream ovar;
    switch (_id.first)
    {
      case VARCONT:
        ovar << VARCONTNAME;
        break;
      case VARINT:
        ovar << VARINTNAME;
        break;
      case AUXCONT:
        ovar << AUXCONTNAME;
        break;
      case AUXINT:
        ovar << AUXINTNAME;
        break;
      case AUXCST:
        ovar << AUXCSTNAME;
        break;
    }
    ovar << _id.second;
    return ovar.str();
  }
  /** @} */

 private:
  //! @brief pointer to underlying polytope
  mutable PolImg<T>* _img;
  //! @brief pointer to underlying DAG variable (null for AUXCST)
  FFVar const* _var;
  //! @brief numeric value for AUXCST variables
  FFNum _cst;
  //! @brief variable range
  T _range;
  //! @brief variable identifier (type and index)
  t_idVar _id;
  //! @brief flag indicating whether cuts have already been generated for the
  //! associated operation
  mutable bool _hascuts;
  //! @brief variable break-points
  mutable std::set<double> _breakpts;
  //! @brief variable subdivision w.r.t. break-points
  mutable std::pair<std::vector<double>, std::vector<PolVar<T>>> _subdiv;

  //! @brief set as DAG variable <a>X</a> in polytope image <a>P</a> with range
  //! <a>B</a>
  void
  _set(PolImg<T>* P, FFVar const& X, T const& B, const bool cont,
       const unsigned index)
  {
    _img   = P;
    _var   = &X;
    _range = (!_var->cst() ? B : _var->num().val());
    _id    = std::make_pair(cont ? VARCONT : VARINT, index);
    _breakpts.clear();
    reset_subdiv();
    reset_cuts();
  }
  //! @brief set as auxiliary variable in polytope image <a>P</a> with range
  //! <a>B</a>
  void
  _set(PolImg<T>* P, const T& B, const bool cont, const unsigned index)
  {
    _img   = P;
    _var   = nullptr;
    _range = B;
    _id    = std::make_pair(cont ? AUXCONT : AUXINT, index);
    _breakpts.clear();
    reset_subdiv();
    reset_cuts();
  }
  //! @brief update variable bounds and type
  void
  _update(const T& B)
  {
    _range = B;
  }
  //! @brief update variable bounds and type
  void
  _update(const bool cont)
  {
    _id.first = (cont ? VARCONT : VARINT);
  }

  //! @brief push variable subdivision
  void
  _push_subdiv(double pt) const
  {
    if (!_img) return;
    // Auxiliary variable: no counterpart in the DAG, subdivision kept locally
    if (!_var)
    {
      _subdiv.first.push_back(pt);
      return;
    }
    auto itVar = _img->_Vars.find(_var->id());
    if (itVar == _img->_Vars.end()) return;
    itVar->second->_subdiv.first.push_back(pt);
    if (this != itVar->second) _subdiv.first.push_back(pt);
  }
  //! @brief push variable subdivision
  void
  _push_subdiv(PolVar<T> var) const
  {
    if (!_img) return;
    // Auxiliary variable: no counterpart in the DAG, subdivision kept locally
    if (!_var)
    {
      _subdiv.second.push_back(var);
      return;
    }
    auto itVar = _img->_Vars.find(_var->id());
    if (itVar == _img->_Vars.end()) return;
    itVar->second->_subdiv.second.push_back(var);
    if (this != itVar->second) _subdiv.second.push_back(var);
  }

 public:
  /**
   *  @{
   */
  //! @brief Constructor for a constant value <a>d</a> (default)
  PolVar(double const& d = 0.)
      : _img(nullptr),
        _var(nullptr),
        _cst(d),
        _range(d),
        _id(AUXCST, 0),
        _hascuts(false)
  {
  }
  //! @brief Constructor for a constant value <a>n</a>
  PolVar(int const n)
      : _img(nullptr),
        _var(nullptr),
        _cst(n),
        _range(n),
        _id(AUXCST, 0),
        _hascuts(false)
  {
  }
  //! @brief Constructor for DAG variable <a>X</a> in polyhedral image <a>P</a>
  //! with range <a>B</a>
  PolVar(PolImg<T>* P, FFVar const& X, T const& B = 0., const bool cont = true)
      : _var(nullptr), _cst()
  {
    set(P, X, B, cont);
  }
  //! @brief Constructor for auxiliary variable in polyhedral image <a>P</a>
  //! with range <a>B</a>
  PolVar(PolImg<T>* P, T const& B = 0., const bool cont = true)
      : _var(nullptr), _cst()
  {
    set(P, B, cont);
  }
  //! @brief Copy constructor for a polyhedral image <a>P</a>
  PolVar(PolVar<T> const& P)
      : _img(P._img),
        _var(P._var),
        _cst(P._cst),
        _range(P._range),
        _id(P._id),
        _hascuts(P._hascuts),
        _breakpts(P._breakpts),
        _subdiv(P._subdiv)
  {
  }
  //! @brief move constructor for a polyhedral image <a>P</a>
  PolVar(PolVar<T>&& P)
      : _img(P._img),
        _var(P._var),
        _cst(P._cst),
        _range(std::move(P._range)),
        _id(P._id),
        _hascuts(P._hascuts),
        _breakpts(std::move(P._breakpts)),
        _subdiv(std::move(P._subdiv))
  {
  }

  //! @brief Destructor
  virtual ~PolVar() {};

  //! @brief Update range <a>B</a> and type <a>cont</a> of variable in polytope
  //! image
  PolVar<T>&
  update(T const& B)
  {
    if (!_img) return *this;
    PolVar<T>* polvar = _img->_update_var(_var, B);
    if (polvar != nullptr) *this = *polvar;
    reset_subdiv();
    reset_cuts();
    return *this;
  }
  //! @brief Update range <a>B</a> and type <a>cont</a> of variable in polytope
  //! image
  PolVar<T>&
  update(bool const cont)
  {
    if (!_img) return *this;
    PolVar<T>* polvar = _img->_update_var(_var, cont);
    if (polvar != nullptr) *this = *polvar;
    reset_subdiv();
    reset_cuts();
    return *this;
  }
  //! @brief set as DAG variable <a>X</a> in polytope image <a>P</a> with range
  //! <a>B</a>
  PolVar<T>&
  set(PolImg<T>* P, FFVar const& X, T const& B = 0., const bool cont = true)
  {
    *this = *P->_append_var(&X, B, cont);
    _breakpts.clear();
    reset_subdiv();
    reset_cuts();
    return *this;
  }
  //! @brief set as auxiliary variable in polytope image <a>P</a> with range
  //! <a>B</a>
  PolVar<T>&
  set(PolImg<T>* P, T const& B = 0., const bool cont = true)
  {
    *this = *P->_append_aux(B, cont);
    _breakpts.clear();
    reset_subdiv();
    reset_cuts();
    return *this;
  }

  //! @brief get variable integrality
  bool
  discr() const
  {
    return (_id.first == VARINT || _id.first == AUXINT ? true : false);
  }
  //! @brief get variable constness
  bool
  cst() const
  {
    return _id.first == AUXCST;
  }
  //! @brief get variable range
  T
  range() const
  {
    return _range;
  }  //_var.cst()? _var.num().val(): _range; }
  //{ return _range; }
  //! @brief get pointer to polytopic image
  PolImg<T>*
  image() const
  {
    return _img;
  }
  //! @brief get pointer to variable identifier
  t_idVar
  id() const
  {
    return _id;
  }
  //! @brief get const reference to DAG variable (must not be AUXCST)
  FFVar const&
  var()
  {
    return *_var;
  }
  //! @brief get const reference to DAG variable (must not be AUXCST)
  FFVar const&
  var() const
  {
    return *_var;
  }

  //! @brief add variable break-points
  void add_breakpt(const double& bkpt) const;
  //! @brief get variable break-points
  std::set<double>&
  breakpts() const
  {
    return _breakpts;
  }

  //! @brief get variable subdivision
  const std::pair<std::vector<double>, std::vector<PolVar<T>>>&
  subdiv() const
  {
    return _subdiv;
  }
  //! @brief reset variable subdivision
  void
  reset_subdiv() const
  {
    _subdiv.first.clear();
    _subdiv.second.clear();
  }
  //! @brief create variable subdivision
  const std::vector<double>& create_subdiv(const double& XL, const double& XU,
                                           const bool reset = false) const;
  //! @brief set SOS2 variable subdivision
  const std::vector<PolVar<T>>& SOS2_subdiv(FFOp* pOp        = nullptr,
                                            const bool reset = false) const;
  //! @brief set linear binary variable subdivision
  const std::vector<PolVar<T>>& BIN_subdiv(FFOp* pOp        = nullptr,
                                           const bool reset = false) const;
  //! @brief set linear continuous variable (relaxed) subdivision
  const std::vector<PolVar<T>>& CONT_subdiv(FFOp* pOp        = nullptr,
                                            const bool reset = false) const;

  //! @brief get cuts flag
  bool
  has_cuts() const
  {
    return _hascuts;
  }
  //! @brief reset cuts flag to false
  void
  reset_cuts() const
  {
    _hascuts = false;
  }
  //! @brief set cuts flag to true
  void
  set_cuts() const
  {
    _hascuts = true;
  }

  //! @brief Public overloads
  PolVar<T>& operator=(const PolVar<T>&);
  PolVar<T>& operator=(const double);
  PolVar<T>& operator=(const int);

  PolVar<T>& operator+=(const PolVar<T>&);
  PolVar<T>& operator-=(const PolVar<T>&);
  PolVar<T>& operator*=(const PolVar<T>&);
  PolVar<T>& operator/=(const PolVar<T>&);
  /** @} */
};

template <typename T>
inline std::string PolVar<T>::VARCONTNAME = "V";
template <typename T>
inline std::string PolVar<T>::VARINTNAME = "Y";
template <typename T>
inline std::string PolVar<T>::AUXCONTNAME = "W";
template <typename T>
inline std::string PolVar<T>::AUXINTNAME = "Z";
template <typename T>
inline std::string PolVar<T>::AUXCSTNAME = "C";

//! @brief C++ structure for ordering of polytopic variables
template <class T>
struct lt_PolVar
{
  bool
  operator()(const PolVar<T>* Var1, const PolVar<T>* Var2) const
  {
    // Order variables/constants w.r.t. their types first
    if (Var1->_id.first < Var2->_id.first) return true;
    if (Var1->_id.first > Var2->_id.first) return false;
    // If variables, order w.r.t. their index next
    switch (Var1->_id.first)
    {
      case PolVar<T>::VARCONT:
      case PolVar<T>::VARINT:
      case PolVar<T>::AUXCONT:
      case PolVar<T>::AUXINT:
        if (Var1->_id.second < Var2->_id.second) return true;
        if (Var1->_id.second > Var2->_id.second) return false;
        break;
      case PolVar<T>::AUXCST:
        lt_FFNum ltNum;
        return ltNum(&Var1->_cst, &Var2->_cst);
        break;
    }
    return false;
  }
};

template <class T>
inline std::ostream&
operator<<(std::ostream& out, const PolVar<T>& P)
{
  return out << P.name();
}

template <class T>
inline PolVar<T>&
PolVar<T>::operator=(const PolVar<T>& P)
{
  _img      = P._img;
  _var      = P._var;
  _cst      = P._cst;
  _range    = P._range;
  _id       = P._id;
  _hascuts  = P._hascuts;
  _breakpts = P._breakpts;
  _subdiv   = P._subdiv;
  return *this;
}

template <class T>
inline PolVar<T>&
PolVar<T>::operator=(const double d)
{
  _img     = 0;
  _var     = nullptr;
  _cst     = FFNum(d);
  _range   = d;
  _id      = std::make_pair(AUXCST, 0);
  _hascuts = false;
  _breakpts.clear();
  reset_subdiv();
  return *this;
}

template <class T>
inline PolVar<T>&
PolVar<T>::operator=(const int n)
{
  _img     = 0;
  _var     = nullptr;
  _cst     = FFNum(n);
  _range   = n;
  _id      = std::make_pair(AUXCST, 0);
  _hascuts = false;
  _breakpts.clear();
  reset_subdiv();
  return *this;
}

template <typename T>
inline PolVar<T>&
PolVar<T>::operator+=(const PolVar<T>& P1)
{
  if (_img && P1._img && _img != P1._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = _img ? _img : P1._img;
  FFBase* dag    = (_id.first == AUXCST) ? P1._var->dag() : _var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  *this          = *img->_append_var(pFFVarR, _range + P1._range, true);
  return *this;
}

template <typename T>
inline PolVar<T>&
PolVar<T>::operator-=(const PolVar<T>& P1)
{
  if (_img && P1._img && _img != P1._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = _img ? _img : P1._img;
  FFBase* dag    = (_id.first == AUXCST) ? P1._var->dag() : _var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  *this          = *img->_append_var(pFFVarR, _range - P1._range, true);
  return *this;
}

template <typename T>
inline PolVar<T>&
PolVar<T>::operator*=(const PolVar<T>& P1)
{
  if (_img && P1._img && _img != P1._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = _img ? _img : P1._img;
  FFBase* dag    = (_id.first == AUXCST) ? P1._var->dag() : _var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR  = dag->curOp()->varout[0];
  bool const cont = discr() && P1.discr() ? false : true;
  *this           = *img->_append_var(pFFVarR, _range * P1._range, cont);
  return *this;
}

template <typename T>
inline PolVar<T>&
PolVar<T>::operator/=(const PolVar<T>& P1)
{
  if (_img && P1._img && _img != P1._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = _img ? _img : P1._img;
  FFBase* dag    = (_id.first == AUXCST) ? P1._var->dag() : _var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  *this          = *img->_append_var(pFFVarR, _range / P1._range, true);
  return *this;
}

template <typename T>
inline void
PolVar<T>::add_breakpt(double const& bkpt) const
{
  if (!_img || !_var) return;
  auto itVar = _img->_Vars.find(_var->id());
  if (itVar == _img->_Vars.end()) return;
  double atol = _img->options.BREAKPOINT_ATOL,
         rtol = _img->options.BREAKPOINT_RTOL;
  // Reject breakpoint if at lower/upper bound of current interval
  if (isequal(Op<T>::l(itVar->second->range()), bkpt, atol, rtol) ||
      isequal(Op<T>::u(itVar->second->range()), bkpt, atol, rtol))
    return;
  // Reject breakpoint if at lower/upper bound of current interval
  auto itL = _breakpts.lower_bound(bkpt);
  if (itL != _breakpts.end() && isequal(*itL, bkpt, atol, rtol)) return;
  if (itL != _breakpts.begin() && isequal(*(--itL), bkpt, atol, rtol)) return;
  // auto itU = _breakpts.upper_bound( bkpt );
  // if( itU!=_breakpts.end() && isequal( *itU, bkpt, atol, rtol ) ) return;
  itVar->second->_breakpts.insert(bkpt);
  itVar->second->reset_subdiv();
  _breakpts.insert(bkpt);
  reset_subdiv();
}

template <typename T>
inline std::vector<double> const&
PolVar<T>::create_subdiv(double const& XL, double const& XU,
                         bool const reset) const
{
  if (!reset && !_subdiv.first.empty()) return _subdiv.first;
  if (reset && !_subdiv.first.empty()) reset_subdiv();
  _push_subdiv(XL);
  if (!_breakpts.empty())
  {
    for (auto it = _breakpts.upper_bound(XL); it != _breakpts.end() && *it < XU;
         ++it)
      _push_subdiv(*it);
  }
  _push_subdiv(XU);
  return _subdiv.first;
}

template <typename T>
inline std::vector<PolVar<T>> const&
PolVar<T>::CONT_subdiv(FFOp* pOp, bool const reset) const
{
  if (!reset && !_subdiv.second.empty()) return _subdiv.second;
  if (reset && !_subdiv.second.empty()) _subdiv.second.clear();
  if (!_img) return _subdiv.second;

  size_t const NINTS = _subdiv.first.size() - 1;
  _img->_coef.resize(NINTS);
  for (unsigned isub = 0; isub < NINTS; isub++)
  {
    _img->_coef[isub] = _subdiv.first[isub] - _subdiv.first[isub + 1];
    _push_subdiv(PolVar<T>(_img, Op<T>::zeroone(), true));
  }
  _img->add_cut(pOp, PolCut<T>::EQ, _subdiv.first[0], NINTS,
                _subdiv.second.data(), _img->_coef.data(), *this, 1.);

  for (unsigned isub = 0; isub < NINTS - 1; isub++)
    _img->add_cut(pOp, PolCut<T>::LE, 0., _subdiv.second[isub + 1], 1.,
                  _subdiv.second[isub], -1.);

  return _subdiv.second;
}

template <typename T>
inline std::vector<PolVar<T>> const&
PolVar<T>::BIN_subdiv(FFOp* pOp, bool const reset) const
{
  if (!reset && !_subdiv.second.empty()) return _subdiv.second;
  if (reset && !_subdiv.second.empty()) _subdiv.second.clear();
  if (!_img) return _subdiv.second;

  size_t const NINTS = _subdiv.first.size() - 1;
  _img->_coef.resize(NINTS);
  for (unsigned isub = 0; isub < NINTS; isub++)
  {
    _img->_coef[isub] = _subdiv.first[isub] - _subdiv.first[isub + 1];
    _push_subdiv(PolVar<T>(_img, Op<T>::zeroone(), true));
  }
  _img->add_cut(pOp, PolCut<T>::EQ, _subdiv.first[0], NINTS,
                _subdiv.second.data(), _img->_coef.data(), *this, 1.);

  for (unsigned isub = 0; isub < NINTS - 1; isub++)
  {
    _push_subdiv(PolVar<T>(_img, Op<T>::zeroone(), false));
    _img->add_cut(pOp, PolCut<T>::LE, 0., _subdiv.second[NINTS + isub], 1.,
                  _subdiv.second[isub], -1.);
    _img->add_cut(pOp, PolCut<T>::GE, 0., _subdiv.second[NINTS + isub], 1.,
                  _subdiv.second[isub + 1], -1.);
  }

  return _subdiv.second;
}

template <typename T>
inline std::vector<PolVar<T>> const&
PolVar<T>::SOS2_subdiv(FFOp* pOp, bool const reset) const
{
  if (!reset && !_subdiv.second.empty()) return _subdiv.second;
  if (reset && !_subdiv.second.empty()) _subdiv.second.clear();
  if (!_img) return _subdiv.second;

  size_t const NINTS = _subdiv.first.size();
  _img->_coef.resize(NINTS);
  for (unsigned isub = 0; isub < NINTS; isub++)
  {
    _img->_coef[isub] = (double)isub;
    _push_subdiv(
        PolVar<T>(_img, Op<T>::zeroone(), true));  // continuous auxiliaries
  }
  _img->add_cut(pOp, PolCut<T>::EQ, 1., NINTS, _subdiv.second.data(), 1.);
  _img->add_cut(pOp, PolCut<T>::EQ, 0., NINTS, _subdiv.second.data(),
                _subdiv.first.data(), *this, -1.);
  _img->add_cut(pOp, PolCut<T>::SOS2, 0., NINTS, _subdiv.second.data(),
                _img->_coef.data());

  return _subdiv.second;
}

//! @brief C++ structure for ordering of monomial pairs
template <class T>
struct lt_pqPolVar
{
  // Comparison operator
  bool
  operator()(std::pair<const PolVar<T>*, const PolVar<T>*> const& pVar1,
             std::pair<const PolVar<T>*, const PolVar<T>*> const& pVar2) const
  {
    // Order based on first monomial first
    if (lt_PolVar<T>()(pVar1.first, pVar2.first)) return true;
    if (lt_PolVar<T>()(pVar2.first, pVar1.first)) return false;
    // Order based on second monomial next
    if (lt_PolVar<T>()(pVar1.second, pVar2.second)) return true;
    if (lt_PolVar<T>()(pVar2.second, pVar1.second)) return false;
    // Pairs are identical on reaching this point
    return false;
  }
};

//! @brief C++ structure for holding information about linear-quadratic
//! subexpressions in a polytopic image
////////////////////////////////////////////////////////////////////////
//! mc::PolLQExpr is a C++ structure for holding information about
//! linear or quadratic subexpressions in a polytopic image.
////////////////////////////////////////////////////////////////////////
template <class T>
class PolLQExpr
////////////////////////////////////////////////////////////////////////
{
 private:
  //! @brief Map of variables and coefficients in linear terms
  std::map<const PolVar<T>*, double, lt_PolVar<T>> _terms;
  //! @brief Vector of coefficients in linear terms
  std::vector<double> _coef;
  //! @brief Vector of variables in linear terms
  std::vector<PolVar<T>> _var;
  //! @brief Map of variables and coefficients in linear terms
  std::map<std::pair<const PolVar<T>*, const PolVar<T>*>, double,
           lt_pqPolVar<T>>
      _qterms;
  //! @brief Vector of coefficients in quadratic terms
  std::vector<double> _qcoef;
  //! @brief Vector of variables in quadratic terms
  std::vector<PolVar<T>> _qvar1;
  //! @brief Vector of variables in quadratic terms
  std::vector<PolVar<T>> _qvar2;
  //! @brief Constant term
  double _const;

 public:
  //! @brief Constructor for linear-quadratic expression
  PolLQExpr(PolVar<T> const* Var) : _const(0.)
  {
    _terms.insert(std::make_pair(Var, 1.));
  }
  //! @brief Add constant term <a>cst</a>
  void
  add(const double cst)
  {
    _const += cst;
  }
  //! @brief Add linear term <a>coef * Var</a>
  void
  add(const double coef, const PolVar<T>* Var)
  {
    auto itVar = _terms.find(Var);
    if (itVar != _terms.end())
      itVar->second += coef;
    else
      _terms.insert(std::make_pair(Var, coef));
  }
  //! @brief Add quadratic term <a>coef * Var1 * Var2</a>
  void
  add(const double coef, const PolVar<T>* Var1, const PolVar<T>* Var2)
  {
    if (lt_PolVar<T>()(Var2, Var1))
      return add(coef, Var2, Var1);  // enforce ordering in quadratic terms
    auto itVar = _qterms.find(std::make_pair(Var1, Var2));
    if (itVar != _qterms.end())
      itVar->second += coef;
    else
      _qterms.insert(std::make_pair(std::make_pair(Var1, Var2), coef));
  }
  //! @brief Substitute variable <a>Res</a> with term <a>coef * Var1 * Var2</a>
  bool
  substitute(const PolVar<T>* Res, const double coef, const PolVar<T>* Var1,
             const PolVar<T>* Var2)
  {
    auto itRes = _terms.find(Res);
    if (itRes == _terms.end()) return false;
    add(itRes->second * coef, Var1, Var2);
    _terms.erase(itRes);
    return true;
  }
  //! @brief Substitute variable <a>Res</a> with term <a>coef * Var</a>
  bool
  substitute(const PolVar<T>* Res, const double coef, const PolVar<T>* Var)
  {
    auto itRes = _terms.find(Res);
    if (itRes == _terms.end()) return false;
    add(itRes->second * coef, Var);
    _terms.erase(itRes);
    return true;
  }
  //! @brief Substitute variable <a>Res</a> with term <a>cst</a>
  bool
  substitute(const PolVar<T>* Res, const double cst)
  {
    auto itRes = _terms.find(Res);
    if (itRes == _terms.end()) return false;
    add(itRes->second * cst);
    _terms.erase(itRes);
    return true;
  }
  //! @brief Substitute variable <a>Res</a> with term <a>coef * Var + cst</a>
  bool
  substitute(const PolVar<T>* Res, const double coef, const PolVar<T>* Var,
             const double cst)
  {
    auto itRes = _terms.find(Res);
    if (itRes == _terms.end()) return false;
    add(itRes->second * coef, Var);
    add(itRes->second * cst);
    _terms.erase(itRes);
    return true;
  }
  //! @brief Substitute variable <a>Res</a> with term <a>coef1 * Var1 + coef2 *
  //! Var2</a>
  bool
  substitute(const PolVar<T>* Res, const double coef1, const PolVar<T>* Var1,
             const double coef2, const PolVar<T>* Var2)
  {
    auto itRes = _terms.find(Res);
    if (itRes == _terms.end()) return false;
    add(itRes->second * coef1, Var1);
    add(itRes->second * coef2, Var2);
    _terms.erase(itRes);
    return true;
  }
  //! @brief Return constant term
  const double
  cst() const
  {
    return _const;
  }
  //! @brief Return coefficient array for linear terms
  const double*
  coef()
  {
    _coef.resize(_terms.size());
    auto it = _terms.cbegin();
    for (unsigned i = 0; it != _terms.cend(); ++it, i++) _coef[i] = it->second;
    return _coef.data();
  }
  //! @brief Return variable array for linear terms
  const PolVar<T>*
  var()
  {
    _var.resize(_terms.size());
    auto it = _terms.cbegin();
    for (unsigned i = 0; it != _terms.cend(); ++it, i++) _var[i] = *it->first;
    return _var.data();
  }
  //! @brief Return number of linear terms
  const unsigned
  size() const
  {
    return _terms.size();
  }
  //! @brief Return coefficient array for quadratic terms
  const double*
  qcoef()
  {
    _qcoef.resize(_qterms.size());
    auto it = _qterms.cbegin();
    for (unsigned i = 0; it != _qterms.cend(); ++it, i++)
      _qcoef[i] = it->second;
    return _qcoef.data();
  }
  //! @brief Return left variable array for quadratic terms
  const PolVar<T>*
  qvar1()
  {
    _qvar1.resize(_qterms.size());
    auto it = _qterms.cbegin();
    for (unsigned i = 0; it != _qterms.cend(); ++it, i++)
      _qvar1[i] = *it->first.first;
    return _qvar1.data();
  }
  //! @brief Return right variable array for quadratic terms
  const PolVar<T>*
  qvar2()
  {
    _qvar2.resize(_qterms.size());
    auto it = _qterms.cbegin();
    for (unsigned i = 0; it != _qterms.cend(); ++it, i++)
      _qvar2[i] = *it->first.second;
    return _qvar2.data();
  }
  //! @brief Return number of quadratic terms
  const unsigned
  qsize() const
  {
    return _qterms.size();
  }
};

//! @brief C++ template class for defining cuts in a polytopic image
////////////////////////////////////////////////////////////////////////
//! mc::PolCut is a C++ template class defining cuts in a polytopic
//! image.
////////////////////////////////////////////////////////////////////////
template <class T>
class PolCut
////////////////////////////////////////////////////////////////////////
{
  // friends of class PolCut for operator overloading
  template <class U>
  friend std::ostream& operator<<(std::ostream&, PolCut<U> const&);

 public:
  /**
   *  @{
   */
  //! @brief Enumeration type for cuts and special sets
  enum TYPE
  {
    EQ = 0,  //!< Equality constraint Ax=b
    LE,      //!< Inequality constraint Ax<=b
    GE,      //!< Inequality constraint Ax>=b
    SOS1,    //!< SOS1-type constraint
    SOS2,    //!< SOS2-type constraint
    NLIN     //!< Nonlinear univariate constraint y=f(x)
  };
  /** @} */

 private:
  //! @brief Pointer to defining operation
  FFOp const* _op;
  //! @brief Type of cut
  TYPE _type;
  //! @brief Right-hand side
  double _rhs;
  //! @brief Participating variables in linear terms
  std::vector<PolVar<T>> _var;
  //! @brief Coefficients in linear terms
  std::vector<double> _coef;
  //! @brief Participating variables in quadratic terms
  std::vector<PolVar<T>> _qvar1;
  //! @brief Participating variables in quadratic terms
  std::vector<PolVar<T>> _qvar2;
  //! @brief Coefficients
  std::vector<double> _qcoef;

 public:
  /**
   *  @{
   */
  //! @brief Retreive type of cut
  TYPE
  type() const
  {
    return _type;
  }
  //! @brief Retreive right-hand side
  double const&
  rhs() const
  {
    return _rhs;
  }
  //! @brief Retreive reference to right-hand side
  double&
  rhs()
  {
    return _rhs;
  }
  //! @brief Retreive number of linear terms
  size_t
  nvar() const
  {
    return _var.size();
  }
  //! @brief Retreive coefficients of linear terms
  const double*
  coef() const
  {
    return _coef.data();
  }
  //! @brief Retreive variables of linear terms
  const PolVar<T>*
  var() const
  {
    return _var.data();
  }
  //! @brief Retreive number of quadratic terms
  size_t
  nqvar() const
  {
    return _qvar1.size();
  }
  //! @brief Retreive coefficients of quadratic terms
  const double*
  qcoef() const
  {
    return _qcoef.data();
  }
  //! @brief Retreive variables of quadratic terms
  const PolVar<T>*
  qvar1() const
  {
    return _qvar1.data();
  }
  //! @brief Retreive variables of quadratic terms
  const PolVar<T>*
  qvar2() const
  {
    return _qvar2.data();
  }
  //! @brief Retreive pointer to corresponding operation in DAG
  FFOp const*
  op() const
  {
    return _op;
  }

  //! @brief Constructor for nonlinear cut w/o variable
  PolCut(FFOp const* op, PolVar<T> const& X1)
      : _op(op), _type(NLIN), _rhs(0.), _var(1)
  {
    _var[0] = X1;
  }
  //! @brief Constructor for nonlinear cut w/ 1 variable
  PolCut(FFOp const* op, PolVar<T> const& X1, PolVar<T> const& X2)
      : _op(op), _type(NLIN), _rhs(0.), _var(2)
  {
    _var[0] = X1;
    _var[1] = X2;
  }
  //! @brief Constructor for nonlinear cut w/ 2 variables
  PolCut(FFOp const* op, PolVar<T> const& X1, PolVar<T> const& X2,
         PolVar<T> const& X3)
      : _op(op), _type(NLIN), _rhs(0.), _var(3)
  {
    _var[0] = X1;
    _var[1] = X2;
    _var[2] = X3;
  }
  //! @brief Constructor for nonlinear cut w/ n variables
  PolCut(FFOp const* op, PolVar<T> const& X1, size_t const& n,
         PolVar<T> const* X)
      : _op(op), _type(NLIN), _rhs(0.), _var(n + 1)
  {
    _var[0] = X1;
    for (unsigned i = 0; i < n; i++) _var[1 + i] = X[i];
  }
  //! @brief Constructor for nonlinear cut w/ 1 variable + 1 constant
  PolCut(FFOp const* op, PolVar<T> const& X1, PolVar<T> const& X2,
         double const& b)
      : _op(op), _type(NLIN), _rhs(b), _var(2)
  {
    _var[0] = X1;
    _var[1] = X2;
  }
  //! @brief Constructor for cut w/o participating variable
  PolCut(FFOp const* op, TYPE type, const double& b)
      : _op(op), _type(type), _rhs(b)
  {
  }
  //! @brief Constructor for cut w/ 1 linear variable
  PolCut(FFOp const* op, TYPE type, const double& b, PolVar<T> const& X1,
         double const& a1)
      : _op(op), _type(type), _rhs(b), _var(1), _coef(1)
  {
    _coef[0] = a1;
    _var[0]  = X1;
  }
  //! @brief Constructor for cut w/ 2 linear variables
  PolCut(FFOp const* op, TYPE type, const double& b, PolVar<T> const& X1,
         double const& a1, PolVar<T> const& X2, double const& a2)
      : _op(op), _type(type), _rhs(b), _var(2), _coef(2)
  {
    _coef[0] = a1;
    _coef[1] = a2;
    _var[0]  = X1;
    _var[1]  = X2;
  }
  //! @brief Constructor for cut w/ 3 linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, PolVar<T> const& X1,
         double const& a1, PolVar<T> const& X2, double const& a2,
         PolVar<T> const& X3, double const& a3)
      : _op(op), _type(type), _rhs(b), _var(3), _coef(3)
  {
    _coef[0] = a1;
    _coef[1] = a2;
    _coef[2] = a3;
    _var[0]  = X1;
    _var[1]  = X2;
    _var[2]  = X3;
  }
  //! @brief Constructor for cut w/ 4 linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, PolVar<T> const& X1,
         double const& a1, PolVar<T> const& X2, double const& a2,
         PolVar<T> const& X3, double const& a3, PolVar<T> const& X4,
         double const& a4)
      : _op(op), _type(type), _rhs(b), _var(4), _coef(4)
  {
    _coef[0] = a1;
    _coef[1] = a2;
    _coef[2] = a3;
    _coef[3] = a4;
    _var[0]  = X1;
    _var[1]  = X2;
    _var[2]  = X3;
    _var[3]  = X4;
  }
  //! @brief Constructor for cut w/ <a>n</a> linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, size_t const& n,
         PolVar<T> const* X, double const* a)
      : _op(op), _type(type), _rhs(b), _var(n), _coef(n)
  {
    for (unsigned ivar = 0; ivar < n; ivar++)
    {
      _coef[ivar] = a[ivar];
      _var[ivar]  = X[ivar];
    }
  }
  //! @brief Constructor for cut w/ <a>n</a> linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, size_t const& n,
         PolVar<T> const* X, double const& a0)
      : _op(op), _type(type), _rhs(b), _var(n), _coef(n)
  {
    for (unsigned ivar = 0; ivar < n; ivar++)
    {
      _coef[ivar] = a0;
      _var[ivar]  = X[ivar];
    }
  }
  //! @brief Constructor for cut w/ selection among <a>n</a> linear variables
  PolCut(FFOp const* op, TYPE type, double const& b,
         std::set<unsigned> const& ndx, PolVar<T> const* X, double const* a)
      : _op(op), _type(type), _rhs(b), _var(ndx.size()), _coef(ndx.size())
  {
    std::set<unsigned>::const_iterator it = ndx.begin();
    for (unsigned ivar = 0; it != ndx.end(); ++it, ivar++)
    {
      _coef[ivar] = a[*it];
      _var[ivar]  = X[*it];
    }
  }
  //! @brief Constructor for cut w/ variable and coefficient maps
  template <typename KEY, typename COMP>
  PolCut(FFOp const* op, TYPE type, double const& b,
         std::map<KEY, PolVar<T>, COMP> const& X,
         std::map<KEY, double, COMP> const& a)
      : _op(op), _type(type), _rhs(b), _var(a.size()), _coef(a.size())
  {
    auto ita = a.cbegin();
    for (unsigned ivar = 0; ita != a.cend(); ++ita, ivar++)
    {
      _coef[ivar] = ita->second;
      auto itX    = X.find(ita->first);
      if (itX == X.cend())
        throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::BADCUT);
      _var[ivar] = itX->second;
    }
  }
  //! @brief Constructor for cut w/ <a>n+1</a> linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, size_t const& n,
         PolVar<T> const* X, double const* a, PolVar<T> const& X1,
         double const& a1)
      : _op(op), _type(type), _rhs(b), _var(n + 1), _coef(n + 1)
  {
    for (unsigned ivar = 0; ivar < n; ivar++)
    {
      _coef[ivar] = a[ivar];
      _var[ivar]  = X[ivar];
    }
    _coef[n] = a1;
    _var[n]  = X1;
  }
  //! @brief Constructor for cut w/ <a>n+1</a> linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, size_t const& n,
         PolVar<T> const* X, double const& a0, PolVar<T> const& X1,
         double const& a1)
      : _op(op), _type(type), _rhs(b), _var(n + 1), _coef(n + 1)
  {
    for (unsigned ivar = 0; ivar < n; ivar++)
    {
      _coef[ivar] = a0;
      _var[ivar]  = X[ivar];
    }
    _coef[n] = a1;
    _var[n]  = X1;
  }
  //! @brief Constructor for cut w/ <a>n+2</a> linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, size_t const& n,
         PolVar<T> const* X, double const* a, PolVar<T> const& X1,
         double const& a1, PolVar<T> const& X2, double const& a2)
      : _op(op), _type(type), _rhs(b), _var(n + 2), _coef(n + 2)
  {
    for (unsigned ivar = 0; ivar < n; ivar++)
    {
      _coef[ivar] = a[ivar];
      _var[ivar]  = X[ivar];
    }
    _coef[n]     = a1;
    _var[n]      = X1;
    _coef[n + 1] = a2;
    _var[n + 1]  = X2;
  }
  //! @brief Constructor for cut w/ <a>n+3</a> linear variables
  PolCut(FFOp const* op, TYPE type, double const& b, size_t const& n,
         PolVar<T> const* X, double const* a, PolVar<T> const& X1,
         double const& a1, PolVar<T> const& X2, double const& a2,
         PolVar<T> const& X3, double const& a3)
      : _op(op), _type(type), _rhs(b), _var(n + 3), _coef(n + 3)
  {
    for (unsigned ivar = 0; ivar < n; ivar++)
    {
      _coef[ivar] = a[ivar];
      _var[ivar]  = X[ivar];
    }
    _coef[n]     = a1;
    _var[n]      = X1;
    _coef[n + 1] = a2;
    _var[n + 1]  = X2;
    _coef[n + 2] = a3;
    _var[n + 2]  = X3;
  }
  //! @brief Constructor for cut w/ selection among <a>n</a> linear variables
  //! plus 1 linear variable
  PolCut(FFOp const* op, TYPE type, double const& b,
         std::set<unsigned> const& ndx, PolVar<T> const* X, double const* a,
         PolVar<T> const& X1, double const& a1)
      : _op(op),
        _type(type),
        _rhs(b),
        _var(ndx.size() + 1),
        _coef(ndx.size() + 1)
  {
    std::set<unsigned>::const_iterator it = ndx.begin();
    for (unsigned ivar = 0; it != ndx.end(); ++it, ivar++)
    {
      _coef[ivar] = a[*it];
      _var[ivar]  = X[*it];
    }
    _coef[ndx.size()] = a1;
    _var[ndx.size()]  = X1;
  }
  //! @brief Constructor for cut w/ selection among <a>n</a> linear variables
  //! plus 1 linear variable
  PolCut(FFOp const* op, TYPE type, double const& b,
         std::set<unsigned> const& ndx, PolVar<T> const* X, double const& a,
         PolVar<T> const& X1, double const& a1)
      : _op(op),
        _type(type),
        _rhs(b),
        _var(ndx.size() + 1),
        _coef(ndx.size() + 1)
  {
    std::set<unsigned>::const_iterator it = ndx.begin();
    for (unsigned ivar = 0; it != ndx.end(); ++it, ivar++)
    {
      _coef[ivar] = a;
      _var[ivar]  = X[*it];
    }
    _coef[ndx.size()] = a1;
    _var[ndx.size()]  = X1;
  }
  //! @brief Constructor for cut w/ variable and coefficient maps plus 1 linear
  //! variable
  template <typename KEY, typename COMP>
  PolCut(FFOp const* op, TYPE type, double const& b,
         std::map<KEY, PolVar<T>, COMP> const& X,
         std::map<KEY, double, COMP> const& a, PolVar<T> const& X1,
         double const& a1)
      : _op(op), _type(type), _rhs(b), _var(a.size() + 1), _coef(a.size() + 1)
  {
    auto ita = a.cbegin();
    for (unsigned ivar = 0; ita != a.cend(); ++ita, ivar++)
    {
      _coef[ivar] = ita->second;
      auto itX    = X.find(ita->first);
      if (itX == X.cend())
        throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::BADCUT);
      _var[ivar] = itX->second;
    }
    _coef[a.size()] = a1;
    _var[a.size()]  = X1;
  }
  //! @brief Constructor for cut w/ variable and coefficient maps plus 2 linear
  //! variables
  template <typename KEY, typename COMP>
  PolCut(FFOp const* op, TYPE type, double const& b,
         std::map<KEY, PolVar<T>, COMP> const& X,
         std::map<KEY, double, COMP> const& a, PolVar<T> const& X1,
         double const& a1, PolVar<T> const& X2, double const& a2)
      : _op(op), _type(type), _rhs(b), _var(a.size() + 2), _coef(a.size() + 2)
  {
    auto ita = a.cbegin();
    for (unsigned ivar = 0; ita != a.cend(); ++ita, ivar++)
    {
      _coef[ivar] = ita->second;
      auto itX    = X.find(ita->first);
      if (itX == X.cend())
        throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::BADCUT);
      _var[ivar] = itX->second;
    }
    _coef[a.size()]     = a1;
    _var[a.size()]      = X1;
    _coef[a.size() + 1] = a2;
    _var[a.size() + 1]  = X2;
  }
  //! @brief Constructor for <a>cut</a> defined in another image into <a>img</a>
  PolCut(PolImg<T>* img, PolCut const* cut,
         std::map<PolVar<T> const*, PolVar<T>, lt_PolVar<T>>& mapvar)
      : _op(cut->_op),
        _type(cut->_type),
        _rhs(cut->_rhs),
        _var(cut->_var),
        _coef(cut->_coef),
        _qvar1(cut->_qvar1),
        _qvar2(cut->_qvar2),
        _qcoef(cut->_qcoef)
  {
    // Replace undefined variables with new auxiliary variables
    for (unsigned i = 0; i < _var.size(); ++i)
      _substitute(img, cut->_var[i], _var[i], mapvar);
    for (unsigned i = 0; i < _qvar1.size(); ++i)
      _substitute(img, cut->_qvar1[i], _qvar1[i], mapvar);
    for (unsigned i = 0; i < _qvar2.size(); ++i)
      _substitute(img, cut->_qvar2[i], _qvar2[i], mapvar);
  }
  //! @brief Destructor
  ~PolCut() {}

  //! @brief Append variable to cut
  PolCut<T>&
  append(PolVar<T> const& X)
  {
    _var.push_back(X);
    return *this;
  }
  //! @brief Append linear term to cut
  PolCut<T>&
  append(PolVar<T> const& X, double const& a)
  {
    _coef.push_back(a);
    _var.push_back(X);
    return *this;
  }
  //! @brief Append n linear terms to cut
  PolCut<T>&
  append(size_t const& n, PolVar<T> const* X, double const* a)
  {
    if (a) _coef.insert(_coef.end(), a, a + n);
    _var.insert(_var.end(), X, X + n);
    return *this;
  }
  //! @brief Append quadratic term to cut
  PolCut<T>&
  append(PolVar<T> const& X1, PolVar<T> const& X2, double const& a)
  {
    _qcoef.push_back(a);
    _qvar1.push_back(X1);
    _qvar2.push_back(X2);
    return *this;
  }
  //! @brief Append n quadratic terms to cut
  PolCut<T>&
  append(size_t const& n, PolVar<T> const* X1, PolVar<T> const* X2,
         double const* a)
  {
    _qcoef.insert(_qcoef.end(), a, a + n);
    _qvar1.insert(_qvar1.end(), X1, X1 + n);
    _qvar2.insert(_qvar2.end(), X2, X2 + n);
    return *this;
  }
  //! @brief Fold the terms in constants -- auxiliary constants or constant
  //! DAG variables -- into the right-hand side of a linear or quadratic cut
  PolCut<T>& fold();
  /** @} */

 private:
  //! @brief Private methods to block default compiler methods
  PolCut();

  //! @brief Whether <a>X</a> is a constant, then of value <a>v</a>
  static bool
  _constant(PolVar<T> const& X, double& v)
  {
    switch (X.id().first)
    {
      case PolVar<T>::AUXCST:
        v = Op<T>::l(X.range());
        return true;
      case PolVar<T>::VARCONT:
      case PolVar<T>::VARINT:
        if (!X.var().cst()) return false;
        v = X.var().num().val();
        return true;
      default:
        return false;
    }
  }

  //! @brief Substitute variable from another image as new auxliary into
  //! <a>img</a>
  void
  _substitute(PolImg<T>* img, PolVar<T> const& refvar, PolVar<T>& newvar,
              std::map<PolVar<T> const*, PolVar<T>, lt_PolVar<T>>& mapvar)
  {
    // Nothing to do if newvar already mapped
    auto itv = mapvar.find(&refvar);
    if (itv != mapvar.end())
    {
      newvar = itv->second;
      return;
    }
    // Otherwise append new auxiliary
    switch (refvar.id().first)
    {
      case PolVar<T>::VARCONT:
      case PolVar<T>::AUXCONT:
        newvar.set(img, refvar.range(), true);
        break;
      case PolVar<T>::VARINT:
      case PolVar<T>::AUXINT:
        newvar.set(img, refvar.range(), false);
        break;
      case PolVar<T>::AUXCST:
      default:
        throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::BADCUT);
    }
    // Update map
    mapvar[&refvar] = newvar;
  }
};

template <class T>
inline PolCut<T>&
PolCut<T>::fold()
{
  if (_type != EQ && _type != LE && _type != GE) return *this;

  double v1, v2;
  // Linear terms
  if (_coef.size() == _var.size())
  {
    size_t k = 0;
    for (size_t i = 0; i < _var.size(); ++i)
    {
      if (_constant(_var[i], v1))
      {
        _rhs -= _coef[i] * v1;
        continue;
      }
      _var[k]  = _var[i];
      _coef[k] = _coef[i];
      ++k;
    }
    _var.resize(k);
    _coef.resize(k);
  }
  // Quadratic terms: a constant factor makes a linear term
  size_t k = 0;
  for (size_t i = 0; i < _qvar1.size(); ++i)
  {
    bool const c1 = _constant(_qvar1[i], v1), c2 = _constant(_qvar2[i], v2);
    if (c1 && c2)
      _rhs -= _qcoef[i] * v1 * v2;
    else if (c1)
      append(_qvar2[i], _qcoef[i] * v1);
    else if (c2)
      append(_qvar1[i], _qcoef[i] * v2);
    else
    {
      _qvar1[k] = _qvar1[i];
      _qvar2[k] = _qvar2[i];
      _qcoef[k] = _qcoef[i];
      ++k;
      continue;
    }
  }
  _qvar1.resize(k);
  _qvar2.resize(k);
  _qcoef.resize(k);
  return *this;
}

template <class T>
inline std::ostream&
operator<<(std::ostream& out, PolCut<T> const& cut)
{
  const int iprec = 5;
  out << std::right << std::scientific << std::setprecision(iprec);

  switch (cut._type)
  {
    case PolCut<T>::EQ:
    case PolCut<T>::LE:
    case PolCut<T>::GE:
      for (unsigned k = 0; k < cut.nvar(); k++)
      {
        if (isequal(cut._coef[k], 0.))
          out << " + " << std::setw(iprec + 6) << 0.;
        else if (cut._coef[k] > 0.)
          out << " + " << std::setw(iprec + 6) << cut._coef[k];
        else
          out << " - " << std::setw(iprec + 6) << -cut._coef[k];
        out << cut._var[k].name();
      }
      for (unsigned k = 0; k < cut.nqvar(); k++)
      {
        if (isequal(cut._qcoef[k], 0.))
          out << " + " << std::setw(iprec + 6) << 0.;
        else if (cut._qcoef[k] > 0.)
          out << " + " << std::setw(iprec + 6) << cut._qcoef[k];
        else
          out << " - " << std::setw(iprec + 6) << -cut._qcoef[k];
        out << cut._qvar1[k].name() << "." << cut._qvar2[k].name();
      }
      if (cut._type == PolCut<T>::EQ)
        out << " = ";
      else if (cut._type == PolCut<T>::LE)
        out << " <= ";
      else
        out << " >= ";
      out << std::setw(iprec + 6) << cut._rhs;
      break;

    case PolCut<T>::SOS1:
    case PolCut<T>::SOS2:
      out << " {";
      for (unsigned k = 0; k < cut.nvar(); k++)
        out << " " << cut._var[k].name();
      out << " }";
      if (cut._type == PolCut<T>::SOS1) out << " SOS1";
      if (cut._type == PolCut<T>::SOS2) out << " SOS2";
      break;

    case PolCut<T>::NLIN:
      out << " ";
      switch (cut._op->type)
      {
        case FFOp::CHEB:
        case FFOp::IPOW:
          out << cut._var[0].name() << " = " << cut._op->name() << "("
              << cut._var[1].name() << ", " << cut._op->varin[1]->num().n
              << ")";
          break;
        case FFOp::DPOW:
          out << cut._var[0].name() << " = " << cut._op->name() << "("
              << cut._var[1].name() << ", " << cut._op->varin[1]->num().x
              << ")";
          break;
        case FFOp::SQR:
        case FFOp::SQRT:
        case FFOp::EXP:
        case FFOp::LOG:
        case FFOp::XLOG:
        case FFOp::FABS:
        case FFOp::FSTEP:
        case FFOp::COS:
        case FFOp::SIN:
        case FFOp::TAN:
        case FFOp::ACOS:
        case FFOp::ASIN:
        case FFOp::ATAN:
        case FFOp::COSH:
        case FFOp::SINH:
        case FFOp::TANH:
        case FFOp::ERF:
          out << cut._var[0].name() << " = " << cut._op->name() << "("
              << cut._var[1].name() << ")";
          break;
        case FFOp::MINF:
        case FFOp::MAXF:
          out << cut._var[0].name() << " = " << cut._op->name() << "("
              << cut._var[1].name() << ", ";
          if (cut._var.size() > 2)
            out << cut._var[2].name();
          else
            out << cut._rhs;
          out << ")";
          break;
        default:
          if (cut._op->type >= FFOp::EXTERN)
          {
            out << cut._var[0].name() << " = " << cut._op->name() << "(";
            for (unsigned i = 0; i < cut._op->varin.size() - 1; i++)
              out << cut._var[i].name() << ", ";
            out << cut._var[cut._op->varin.size() - 1].name() << " )";
            break;
          }
          // Should not reach this point
          throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::BADCUT);
      }
  }
  return out;
}

//! @brief C++ structure for ordering of polytopic cuts
template <class T>
struct lt_PolCut
{
  bool
  operator()(PolCut<T> const* Cut1, PolCut<T> const* Cut2) const
  {
    // Order cuts w.r.t. their types first
    if (Cut1->type() < Cut2->type()) return true;
    // then w.r.t. their defining operation next
    return (Cut1->op() && Cut2->op() ? lt_FFOp()(Cut1->op(), Cut2->op())
                                     : false);
  }
};

//! @brief C++ structure for storing subintervals in the outer approximation of
//! a univariate term
////////////////////////////////////////////////////////////////////////
//! mc::OAsub is a C++ structure for storing subintervals in the
//! outer approximation of a convex/concave portion of a univariate
//! function.
////////////////////////////////////////////////////////////////////////
class OAsub
////////////////////////////////////////////////////////////////////////
{
 public:
  //! @brief Constructor
  OAsub(const double LB, const double UB, const double MID, const double GAP)
      : _xL(LB), _xU(UB), _xM(MID), _gap(GAP)
  {
  }
  //! @brief Retreive interval lower bound
  const double
  xL() const
  {
    return _xL;
  }
  //! @brief Retreive interval upper bound
  const double
  xU() const
  {
    return _xU;
  }
  //! @brief Retreive bisection point
  const double
  xM() const
  {
    return _xM;
  }
  //! @brief Retreive maximum gap
  const double
  gap() const
  {
    return _gap;
  }

 private:
  //! @brief Interval lower bound
  double _xL;
  //! @brief Interval upper bound
  double _xU;
  //! @brief Bisection point
  double _xM;
  //! @brief Maximum gap
  double _gap;
};

//! @brief C++ structure for comparison of subintervals in the outer
//! approximation of a univariate term
struct lt_OAsub
{
  bool
  operator()(const OAsub& Dom1, const OAsub& Dom2) const
  {
    return (Dom1.gap() < Dom2.gap());
  }
};

//! @brief C++ class for polytopic image evaluation
////////////////////////////////////////////////////////////////////////
//! mc::PolImg is the main C++ class for evaluation of the polytoptic
//! image of a factorable function. Propagation of the image is via
//! lifting, relaxation and out-approximation, and enabled by the
//! propagation of mc::PolVar types. The template parameter corresponds
//! to the type used to propagate variable range. Round-off errors are
//! not accounted for in the computations (non-verified implementation).
////////////////////////////////////////////////////////////////////////
template <typename T>
class PolImg
////////////////////////////////////////////////////////////////////////
{
  friend class PolVar<T>;

  template <typename U>
  friend std::ostream& operator<<(std::ostream&, const PolImg<U>&);

  template <class U>
  friend PolVar<U> operator+(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator+(const PolVar<U>&, const double);
  template <class U>
  friend PolVar<U> operator-(const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator-(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator*(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator*(const PolVar<U>&, const double);
  template <class U>
  friend PolVar<U> operator/(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator/(const double, const PolVar<U>&);
  template <class U>
  friend PolVar<U> operator^(const PolVar<U>&, const PolVar<U>&);

  template <class U>
  friend PolVar<U> inv(const PolVar<U>&);
  template <class U>
  friend PolVar<U> exp(const PolVar<U>&);
  template <class U>
  friend PolVar<U> log(const PolVar<U>&);
  template <class U>
  friend PolVar<U> xlog(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sqrt(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sqr(const PolVar<U>&);
  template <class U>
  friend PolVar<U> pow(const PolVar<U>&, const int);
  template <class U>
  friend PolVar<U> pow(const PolVar<U>&, const double);
  template <class U>
  friend PolVar<U> cheb(const PolVar<U>&, const unsigned);
  template <class U>
  friend PolVar<U> prod(const unsigned, const PolVar<U>*);
  template <class U>
  friend PolVar<U> cos(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sin(const PolVar<U>&);
  template <class U>
  friend PolVar<U> tan(const PolVar<U>&);
  template <class U>
  friend PolVar<U> acos(const PolVar<U>&);
  template <class U>
  friend PolVar<U> asin(const PolVar<U>&);
  template <class U>
  friend PolVar<U> atan(const PolVar<U>&);
  template <class U>
  friend PolVar<U> cosh(const PolVar<U>&);
  template <class U>
  friend PolVar<U> sinh(const PolVar<U>&);
  template <class U>
  friend PolVar<U> tanh(const PolVar<U>&);
  template <class U>
  friend PolVar<U> fabs(const PolVar<U>&);
  template <class U>
  friend PolVar<U> erf(const PolVar<U>&);
  template <class U>
  friend PolVar<U> fstep(const PolVar<U>&);
  template <class U>
  friend PolVar<U> max(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> min(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> lmtd(const PolVar<U>&, const PolVar<U>&);
  template <class U>
  friend PolVar<U> rlmtd(const PolVar<U>&, const PolVar<U>&);

 public:
  //! @brief Container type for main (DAG) variables
  typedef std::unordered_map<FFVar::pt_idVar, PolVar<T>*, hash_FFVarId> t_Vars;
  typedef typename t_Vars::iterator it_Vars;
  //! @brief Container type for auxiliary variables
  typedef std::vector<PolVar<T>*> t_Aux;
  typedef std::vector<PolLQExpr<T>*> t_LQExpr;
  //! @brief Container type for cuts
  typedef std::multiset<PolCut<T>*, lt_PolCut<T>> t_Cuts;
  typedef double (*p_Univ)(const double, const double*, const int*);
  typedef std::pair<double, double> (*p_dUniv)(const double, const double*,
                                               const int*);
  typedef void (PolImg<T>::*p_Cut)(FFOp*, const double, const PolVar<T>&,
                                   const double, const double, const PolVar<T>&,
                                   const double, const double, const double*,
                                   const int*);
  typedef void (PolImg<T>::*p_Cut2)(FFOp*, const PolVar<T>&, const double,
                                    const double, const PolVar<T>&,
                                    const double, const double, const double*,
                                    const int*);
  typedef std::priority_queue<OAsub, std::vector<OAsub>, lt_OAsub> t_OA;

 protected:
  //! @brief Storage container
  std::vector<double> _coef;

  //! @brief Map of main (DAG) variables in polytopic image
  t_Vars _Vars;
  //! @brief Appends new pointer to DAG variable map in polytopic image
  PolVar<T>* _append_var(FFVar const* var, T const& range, bool const cont);
  //! @brief Update range of variable in polytopic image
  PolVar<T>* _update_var(FFVar const* var, T const& range);
  //! @brief Update type of variable in polytopic image
  PolVar<T>* _update_var(FFVar const* var, bool const cont);
  //! @brief Erase all entries in _Vars
  void _erase_vars();
  //! @brief Reset cut-related field _subdiv in _Vars
  void _reset_vars();

  //! @brief List of auxiliary variables in polytopic image
  t_Aux _Aux;
  //! @brief Appends new pointer to auxiliary variable set in polytopic image
  PolVar<T>* _append_aux(T const& range, bool const cont);
  //! @brief Erase all entries in _Aux
  void _erase_aux();

  //! @brief Find operand <a>Var</a> of a cut in polytopic image: returns the
  //! DAG or auxiliary variable held in the image, or a null pointer for a
  //! constant operand, whose value is copied to <a>cst</a>
  PolVar<T> const* _find_operand(PolVar<T> const& Var, double& cst) const;

  //! @brief Whether the range <a>I</a> contains zero, an end included. A
  //! quotient by such a range, or a negative integer power of it, has two
  //! branches there or one that is unbounded: its range is unbounded, as the
  //! interval type returns it (or the interval type refuses it), and the cuts
  //! of a range of one sign do not hold. No cut is appended for the operation
  //! then: its result keeps its bounds alone
  static bool
  _has_zero(T const& I)
  {
    return Op<T>::l(I) <= 0. && Op<T>::u(I) >= 0.;
  }

  //! @brief List of linear-quadratic expressions in polytopic image
  t_LQExpr _LQExpr;
  //! @brief Appends new term to linear-quadratic expression in polytopic image
  PolLQExpr<T>* _append_LQ(PolVar<T> const* varR);
  //! @brief Erase all linear-quadratic expressions in _LQExpr
  void _erase_LQ();

  //! @brief Memory resource backing all PolCut<T> allocations.
  //!        Uses unsynchronized_pool_resource because each PolImg instance is
  //!        owned by a single thread; no cross-instance sharing occurs.
  std::pmr::unsynchronized_pool_resource _cut_pool;

  //! @brief Allocate and construct a PolCut<T> from the pool (C++17-compatible
  //!        placement-new; exception-safe — pool chunk is freed on throw).
  template <typename... Args>
  PolCut<T>*
  _new_cut(Args&&... args)
  {
    void* mem = _cut_pool.allocate(sizeof(PolCut<T>), alignof(PolCut<T>));
    try
    {
      return ::new (mem) PolCut<T>(std::forward<Args>(args)...);
    }
    catch (...)
    {
      _cut_pool.deallocate(mem, sizeof(PolCut<T>), alignof(PolCut<T>));
      throw;
    }
  }

  //! @brief Destroy a PolCut<T> and return its memory to the pool.
  void
  _delete_cut(PolCut<T>* p) noexcept
  {
    p->~PolCut<T>();
    _cut_pool.deallocate(p, sizeof(PolCut<T>), alignof(PolCut<T>));
  }

  //! @brief Set of cuts in polytopic image
  t_Cuts _Cuts;
  //! @brief Erase all entries in _Cuts
  void _erase_cuts();
  //! @brief Erase all entries corresponding to operation <a>op</a> in _Cuts
  void _erase_cuts(FFOp* op);

  //! @brief Computes max distance between function and outer-approximation
  std::pair<double, double> _distmax(p_dUniv f, const double xL,
                                     const double xU, const double* rpar = 0,
                                     const int* ipar = 0) const;
  //! @brief Computes solution of scalar nonlinear equation using the Newton
  //! method
  double _newton(const double x0, const double xL, const double xU, p_dUniv f,
                 const double TOL, const unsigned MAXIT, const double* rusr = 0,
                 const int* iusr = 0) const;
  //! @brief Computes solution of scalar nonlinear equation using the secant
  //! method
  double _secant(const double x0, const double x1, const double xL,
                 const double xU, p_Univ f, const double TOL,
                 const unsigned MAXIT, const double* rusr = 0,
                 const int* iusr = 0) const;
  //! @brief Computes solution of scalar nonlinear equation using the
  //! Golden-section method
  double _goldsect(const double xL, const double xU, p_Univ f, const double TOL,
                   const unsigned MAXIT, const double* rusr = 0,
                   const int* iusr = 0) const;
  //! @brief Iteration of the Golden-section method
  double _goldsect_iter(const bool init, const double a, const double fa,
                        const double b, const double fb, const double c,
                        const double fc, p_Univ f, const double TOL,
                        const unsigned MAXIT, const double* rusr = 0,
                        const int* iusr = 0) const;

  //! @brief Append cuts for bilinear term using piecewise-linear approximation
  bool _pwmccormick_cuts(FFOp* pOp, const PolVar<T>& X1, const double X1L,
                         const double X1U, const PolVar<T>& X2,
                         const double X2L, const double X2U,
                         const PolVar<T>& Y);

  //! @brief Propagate linear cut for binary + operation
  bool _add_LQ_PLUS(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                    FFVar* pVar2);
  //! @brief Propagate linear cut for unary - operation
  bool _add_LQ_NEG(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Propagate linear cut for binary - operation
  bool _add_LQ_MINUS(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                     FFVar* pVar2);
  //! @brief Propagate linear cut for binary * operation
  bool _add_LQ_TIMES(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                     FFVar* pVar2);
  //! @brief Propagate linear cut for binary / operation
  bool _add_LQ_DIV(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                   FFVar* pVar2);
  //! @brief Propagate linear cut for fabs function
  bool _add_LQ_FABS(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Propagate linear cut for fstep function
  bool _add_LQ_FSTEP(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Propagate linear cut for binary min function
  bool _add_LQ_MINF(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                    FFVar* pVar2);
  //! @brief Propagate linear cut for binary max function
  bool _add_LQ_MAXF(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                    FFVar* pVar2);
  //! @brief Propagate linear cut for unary - operation
  bool _add_LQ_SQR(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar);

  //! @brief Append linear cuts for binary intersection
  void _add_cuts_INTER(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2);
  //! @brief Append linear cuts for binary + operation
  void _add_cuts_PLUS(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2);
  //! @brief Append linear cuts for unary - operation
  void _add_cuts_NEG(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for binary - operation
  void _add_cuts_MINUS(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2);
  //! @brief Append linear cuts for binary * operation
  void _add_cuts_TIMES(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2,
                       FFOp* pOp);
  //! @brief Append linear cuts for binary * operation
  void _add_cuts_TIMES(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2);
  //! @brief Append linear cuts for binary * operation between variables
  //! <a>Var1</a> and <a>Var2</a> in polytopic image (DAG or auxiliary)
  void _add_cuts_TIMES(const PolVar<T>* VarR, const PolVar<T>* Var1,
                       const PolVar<T>* Var2, FFOp* pOp);
  //! @brief Append linear cuts for binary / operation
  void _add_cuts_DIV(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2);
  //! @brief Append linear cuts for ipow function
  void _add_cuts_IPOW(const PolVar<T>* VarR, FFVar* pVar, const int iExp);
  //! @brief Append linear cuts for ipow function of a variable of the image
  void _add_cuts_IPOW(const PolVar<T>* VarR, const PolVar<T>* Var1,
                      const int iExp, FFOp* pOp);
  //! @brief Append linear cuts for dpow function
  void _add_cuts_DPOW(const PolVar<T>* VarR, FFVar* pVar, const double dExp);
  //! @brief Append linear cuts for cheb function
  void _add_cuts_CHEB(const PolVar<T>* VarR, FFVar* pVar, const unsigned iOrd);
  //! @brief Append linear cuts for cheb function of a variable of the image
  void _add_cuts_CHEB(const PolVar<T>* VarR, const PolVar<T>* Var1,
                      const unsigned iOrd, FFOp* pOp);
  //! @brief Append linear cuts for n-ary product
  void _add_cuts_PROD(PolVar<T> const* VarR, std::vector<FFVar*> const& vVar);
  //! @brief Append linear cuts for the product of the constant <a>scalR</a>
  //! with the variables <a>vPolVar</a>: the envelopes of the multilinear
  //! term where their ranges are centred at zero (<a>isCen</a>), and
  //! otherwise the bilinear envelopes of a chain of binary products in the
  //! order of the variables, with auxiliary variables for the partial
  //! products
  void _add_cuts_PROD(PolVar<T> const* VarR,
                      std::vector<PolVar<T>> const& vPolVar, double const scalR,
                      bool const isCen, FFOp const* pOp);
  //! @brief Append linear cuts for exp function
  void _add_cuts_EXP(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for log function
  void _add_cuts_LOG(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for xlog function
  void _add_cuts_XLOG(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for erf function
  void _add_cuts_ERF(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for sqr function
  void _add_cuts_SQR(const PolVar<T>* VarR, FFVar* pVar, FFOp* pOp);
  //! @brief Append linear cuts for sqr function
  void _add_cuts_SQR(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for sqr function of variable <a>Var1</a> in
  //! polytopic image (DAG or auxiliary)
  void _add_cuts_SQR(const PolVar<T>* VarR, const PolVar<T>* Var1, FFOp* pOp);
  //! @brief Append linear cuts for sqrt function
  void _add_cuts_SQRT(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for fabs function
  void _add_cuts_FABS(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for fstep function
  void _add_cuts_FSTEP(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for cos function
  void _add_cuts_COS(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for sin function
  void _add_cuts_SIN(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for tan function
  void _add_cuts_TAN(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for acos function
  void _add_cuts_ACOS(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for asin function
  void _add_cuts_ASIN(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for atan function
  void _add_cuts_ATAN(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for cosh function
  void _add_cuts_COSH(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for sinh function
  void _add_cuts_SINH(const PolVar<T>* VarR, FFVar* pVar);
  //! @brief Append linear cuts for tanh function
  void _add_cuts_TANH(const PolVar<T>* VarR, FFVar* pVar);

  //! @brief Append semi-linear cuts for binary min function
  void _add_cuts_MINF(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2);
  //! @brief Append semi-linear cuts for binary min function with constant
  //! operand
  void _add_cuts_MINF(PolVar<T> const* VarR, FFVar* pVar1, double const& Cst2);
  //! @brief Append semi-linear cuts for binary max function
  void _add_cuts_MAXF(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2);
  //! @brief Append semi-linear cuts for binary max function with constant
  //! operand
  void _add_cuts_MAXF(PolVar<T> const* VarR, FFVar* pVar1, double const& Cst2);

  //! @brief propagate linear-quadratic expressions backwards through polyhedral
  //! image
  bool _propagate_aggreg(PolLQExpr<T>*& pLQ, FFOp const* pOp,
                         PolVar<T>* pPolVar);
  //! @brief generate cuts for standard DAG operation
  void _append_cuts_default(FFOp const* pOp, PolVar<T>* pPolVar);
  //! @brief generate cuts for external DAG operation
  void _append_cuts_external(FFOp const* pOp, PolVar<T>* pPolVar);

  //! @brief propagate cuts backwards through polyhedral image
  void _propagate_cuts(FFOp const* pOp, PolVar<T>* pPolVar);

 public:
  /**
   *  @{
   */
  //! @brief Default Constructor
  PolImg() {}

  //! @brief Destructor
  virtual ~PolImg() { reset(); }

  //! @brief PolImg exceptions
  class Exceptions
  {
   public:
    //! @brief Enumeration type for exception handling
    enum TYPE
    {
      ROOT = 1,  //!< Error during root search for obtaining the convex/concave
                 //!< envelope of a univariate term
      INTER,     //!< Error during intersection of two terms (terms do not
                 //!< intersect)
      DIV,       //!< Error during division operation (division by 0)
      CHEB,      //!< Error due to Chebyshev relaxation (range should be [-1,1])
      ENVMIS = -1,      //!< Error due to an operation between variables
                        //!< participating in different polytopic images
      BADCUT  = -2,     //!< Error due to an error during cut generation
      UNAVAIL = -3,     //!< Error due to calling a function/feature not yet
                        //!< implemented in MC++
      NOTALLOWED = -4,  //!< Error due to an operation that is not allowed: in
                        //!< particular one between variables of a polyhedral
                        //!< image outside the evaluation of the DAG that
                        //!< their results belong to
      EXTERNAL = -5,    //!< Invalid external operation
      INTERNAL = -6,    //!< Internal error
      UNDEF    = -33    //!< Undocumented error
    };
    //! @brief Constructor for error <a>ierr</a>
    Exceptions(TYPE ierr = UNDEF) : _ierr(ierr) {}
    //! @brief Inline function returning the error flag
    int
    ierr()
    {
      return _ierr;
    }
    //! @brief Error description
    std::string
    what()
    {
      switch (_ierr)
      {
        case ROOT:
          return "Error during root search";
        case INTER:
          return "Empty intersection between variables";
        case DIV:
          return "Divison by zero";
        case CHEB:
          return "Range in Chebyshev relaxation different from [-1,1]";
        case ENVMIS:
          return "Operation between variables linked to different images";
        case BADCUT:
          return "Error during cut generation";
        case UNAVAIL:
          return "Unavailable feature";
        case NOTALLOWED:
          return "Operation not allowed (variables of a polyhedral image are "
                 "operated on in the "
                 "evaluation of a DAG only)";
        case INTERNAL:
          return "Internal error";
        case EXTERNAL:
          return "Error in external operation";
        case UNDEF:
        default:
          return "Undocumented error";
      }
    }

   private:
    TYPE _ierr;
  };

  //! @brief PolImg options class
  struct Options
  {
    //! @brief Constructor
    Options() { reset(); }

    //! @brief Reset options
    void
    reset()
    {
      AGGREG_LQ        = false;
      ROOT_USE         = true;
      ROOT_MAXIT       = 100;
      ROOT_TOL         = 1e-10;
      SANDWICH_ATOL    = 1e-10;
      SANDWICH_RTOL    = 1e-3;
      SANDWICH_MAXCUT  = 5;
      SANDWICH_RULE    = MAXERR;
      SANDWICH_ADDBKPT = true;
      FRACTIONAL_ATOL = FRACTIONAL_RTOL = DBL_EPSILON;
      BREAKPOINT_TYPE                   = BIN;
      BREAKPOINT_ATOL = BREAKPOINT_RTOL = 1e-5;
      ALLOW_QUAD                        = 0;
      ALLOW_NLIN.clear();
      ALLOW_DISJ.clear();
    }

    //! @brief Assignment operator
    Options&
    operator=(Options const& options)
    {
      AGGREG_LQ        = options.AGGREG_LQ;
      ROOT_USE         = options.ROOT_USE;
      ROOT_MAXIT       = options.ROOT_MAXIT;
      ROOT_TOL         = options.ROOT_TOL;
      SANDWICH_ATOL    = options.SANDWICH_ATOL;
      SANDWICH_RTOL    = options.SANDWICH_RTOL;
      SANDWICH_MAXCUT  = options.SANDWICH_MAXCUT;
      SANDWICH_RULE    = options.SANDWICH_RULE;
      SANDWICH_ADDBKPT = options.SANDWICH_ADDBKPT;
      FRACTIONAL_ATOL  = options.FRACTIONAL_ATOL;
      FRACTIONAL_RTOL  = options.FRACTIONAL_RTOL;
      BREAKPOINT_TYPE  = options.BREAKPOINT_TYPE;
      BREAKPOINT_ATOL  = options.BREAKPOINT_ATOL;
      BREAKPOINT_RTOL  = options.BREAKPOINT_RTOL;
      ALLOW_QUAD       = options.ALLOW_QUAD;
      ALLOW_NLIN       = options.ALLOW_NLIN;
      ALLOW_DISJ       = options.ALLOW_DISJ;
      return *this;
    }

    //! @brief Enumeration type for sandwich strategy
    enum SANDWICH
    {
      BISECT = 0,  //!< Range bisection
      MAXERR       //!< Maximum error rule
    };
    //! @brief Enumeration type for bilinear term relaxation strategy
    enum REFINE
    {
      NONE = 0,  //!< No semi-linear cuts (use secant approximation)
      CONT,  //!< Semilinear cuts with linear relaxed (continuous) reformulation
      BIN,   //!< Semilinear cuts with linear binary reformulation
      SOS2   //!< Semilinear cuts with SOS2 reformulation
    };
    //! @brief Whether or not to aggregate linear expressions in cuts - Default:
    //! true
    bool AGGREG_LQ;
    //! @brief Whether or not to use root search to construct envelopes of
    //! univariate terms - Default: true
    bool ROOT_USE;
    //! @brief Maximal number of iterations in root search - Default: 100
    unsigned ROOT_MAXIT;
    //! @brief Termination tolerance in root search - Default: 1e-10
    double ROOT_TOL;
    //! @brief Absolute tolerance in outer-approximation of univariate terms -
    //! Default: 1e-10
    double SANDWICH_ATOL;
    //! @brief Relative tolerance in outer-approximation of univariate terms -
    //! Default: 1e-3
    double SANDWICH_RTOL;
    //! @brief Maximal number of cuts in outer approximation of univariate terms
    //! - Default: 5
    unsigned SANDWICH_MAXCUT;
    //! @brief Rule for outer-approximation of nonlinear convex/concave terms -
    //! Default: MAXERR
    SANDWICH SANDWICH_RULE;
    //! @brief Absolute tolerance to prevent division by zero - Default: EPS
    double FRACTIONAL_ATOL;
    //! @brief Relative tolerance to prevent division by zero - Default: EPS
    double FRACTIONAL_RTOL;
    //! @brief Rule for piecewise linear cuts of nonlinear convex/concave terms
    //! - Default: NONE
    REFINE BREAKPOINT_TYPE;
    //! @brief Absolute tolerance in adding breakpoints in piecewise linear cuts
    //! - Default: 1e-5
    double BREAKPOINT_ATOL;
    //! @brief Relative tolerance in adding breakpoints in piecewise linear cuts
    //! - Default: 1e-5
    double BREAKPOINT_RTOL;
    //! @brief Whether or not to retain quadratic terms (i.e. square, bilinear)
    //! in polyhedral relaxation - Default: false
    bool ALLOW_QUAD;
    //! @brief Whether the linearization cuts at the breakpoints of a variable
    //! are added to those of the outer-approximation of a univariate term
    //! over its range, so that the cuts only accumulate as breakpoints are
    //! added. Otherwise they come first and count in SANDWICH_MAXCUT:
    //! breakpoints then take the place of the points of SANDWICH_RULE until
    //! they outnumber them, which saves up to SANDWICH_MAXCUT-2 cuts for
    //! each term, and a relaxation refined with more breakpoints need not be
    //! tighter on the convex side of a term - Default: true.
    //! (Declared here, where it does not move the other options)
    bool SANDWICH_ADDBKPT;
    //! @brief Whether or not to retain nonlinear terms in polyhedral relaxation
    //! - Default: {}
    std::set<FFOp::TYPE> ALLOW_NLIN;
    //! @brief Whether or not to retain disjunctive terms (i.e. min, max, abs,
    //! fstep) in polyhedral relaxation - Default: {}
    std::set<FFOp::TYPE> ALLOW_DISJ;
  };

  //! @brief PolImg options handle
  Options options;

  //! @brief Retreive reference to set of DAG variables in polytopic image
  t_Vars&
  Vars()
  {
    return _Vars;
  }

  //! @brief Retreive const reference to set of DAG variables in polytopic image
  t_Vars const&
  Vars() const
  {
    return _Vars;
  }

  //! @brief Retreive reference to list of auxiliary variables in polytopic
  //! image
  t_Aux&
  Aux()
  {
    return _Aux;
  }

  //! @brief Retreive const reference to list of auxiliary variables in
  //! polytopic image
  t_Aux const&
  Aux() const
  {
    return _Aux;
  }

  //! @brief Retreive reference to set of cuts in polytopic image
  t_Cuts&
  Cuts()
  {
    return _Cuts;
  }

  //! @brief Retreive const reference to set of cuts in polytopic image
  t_Cuts const&
  Cuts() const
  {
    return _Cuts;
  }

  //! @brief Reset polytopic image (all participating variables and cuts)
  void
  reset()
  {
    _erase_cuts();
    _erase_vars();
    _erase_aux();
    _erase_LQ();
  }

  //! @brief Appends new nonlinear cut in _Cuts w/o variable
  typename t_Cuts::iterator add_cut(FFOp const* op, const PolVar<T>& X1);
  //! @brief Appends new nonlinear cut in _Cuts w/ 1 variable
  typename t_Cuts::iterator add_cut(FFOp const* op, const PolVar<T>& X1,
                                    const PolVar<T>& X2);
  //! @brief Appends new nonlinear cut in _Cuts w/ 2 variables
  typename t_Cuts::iterator add_cut(FFOp const* op, const PolVar<T>& X1,
                                    const PolVar<T>& X2, const PolVar<T>& X3);
  //! @brief Appends new nonlinear cut in _Cuts w/ n variables
  typename t_Cuts::iterator add_cut(FFOp const* op, const PolVar<T>& X1,
                                    const unsigned n, const PolVar<T>* X);
  //! @brief Appends new nonlinear cut in _Cuts w/ 1 variable + 1 constant
  typename t_Cuts::iterator add_cut(FFOp const* op, const PolVar<T>& X1,
                                    const PolVar<T>& X2, const double X3);
  //! @brief Appends new relaxation cut in _Cuts w/o variable
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b);
  //! @brief Appends new relaxation cut in _Cuts w/ 1 variable
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const PolVar<T>& X1,
                                    const double a1);
  //! @brief Appends new relaxation cut in _Cuts w/ 2 variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const PolVar<T>& X1,
                                    const double a1, const PolVar<T>& X2,
                                    const double a2);
  //! @brief Appends new relaxation cut in _Cuts w/ 3 variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const PolVar<T>& X1,
                                    const double a1, const PolVar<T>& X2,
                                    const double a2, const PolVar<T>& X3,
                                    const double a3);
  //! @brief Appends new relaxation cut in _Cuts w/ 4 variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const PolVar<T>& X1,
                                    const double a1, const PolVar<T>& X2,
                                    const double a2, const PolVar<T>& X3,
                                    const double a3, const PolVar<T>& X4,
                                    const double a4);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const unsigned n,
                                    const PolVar<T>* X, const double* a);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const unsigned n,
                                    const PolVar<T>* X, const double a);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b,
                                    const std::set<unsigned>& ndx,
                                    const PolVar<T>* X, const double* a);
  //! @brief Appends new relaxation cut in _Cuts w/ variable and coefficient
  //! maps
  template <typename KEY, typename COMP>
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b,
                                    const std::map<KEY, PolVar<T>, COMP>& X,
                                    const std::map<KEY, double, COMP>& a);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n+1</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const unsigned n,
                                    const PolVar<T>* X, const double* a,
                                    const PolVar<T>& X1, const double a1);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n+1</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const unsigned n,
                                    const PolVar<T>* X, const double a,
                                    const PolVar<T>& X1, const double a1);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n+1</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const unsigned n,
                                    const PolVar<T>* X, const double* a,
                                    const PolVar<T>& X1, const double a1,
                                    const PolVar<T>& X2, const double a2);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n+1</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b, const unsigned n,
                                    const PolVar<T>* X, const double* a,
                                    const PolVar<T>& X1, const double a1,
                                    const PolVar<T>& X2, const double a2,
                                    const PolVar<T>& X3, const double a3);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n+1</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b,
                                    const std::set<unsigned>& ndx,
                                    const PolVar<T>* X, const double* a,
                                    const PolVar<T>& X1, const double a1);
  //! @brief Appends new relaxation cut in _Cuts w/ <a>n+1</a> variables
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b,
                                    const std::set<unsigned>& ndx,
                                    const PolVar<T>* X, const double& a,
                                    const PolVar<T>& X1, const double a1);
  //! @brief Appends new relaxation cut in _Cuts w/ 1 variable and coefficient
  //! maps
  template <typename KEY, typename COMP>
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b,
                                    const std::map<KEY, PolVar<T>, COMP>& X,
                                    const std::map<KEY, double, COMP>& a,
                                    const PolVar<T>& X1, const double a1);
  //! @brief Appends new relaxation cut in _Cuts w/ 2 variables and coefficient
  //! maps
  template <typename KEY, typename COMP>
  typename t_Cuts::iterator add_cut(FFOp const* op,
                                    const typename PolCut<T>::TYPE type,
                                    const double b,
                                    const std::map<KEY, PolVar<T>, COMP>& X,
                                    const std::map<KEY, double, COMP>& a,
                                    const PolVar<T>& X1, const double a1,
                                    const PolVar<T>& X2, const double a2);

  //! @brief Append linearization cut for nonlinear operation using
  //! outer-approximation
  void add_linearization_cut(FFOp* pOp, const double Xref, const PolVar<T>& X,
                             const double& XL, const double& XU,
                             const PolVar<T>& Y, const double& YL,
                             const double& YU,
                             const typename PolCut<T>::TYPE sense, p_dUniv f,
                             const double* rpar, const int* ipar);
  //! @brief Append cuts for nonlinear operation using outer-approximation
  //! (sandwich algorithm)
  void add_sandwich_cuts(FFOp* pOp, const PolVar<T>& X, const double& XL,
                         const double& XU, const PolVar<T>& Y, const double& YL,
                         const double& YU, const typename PolCut<T>::TYPE sense,
                         p_dUniv f, const double* rpar = nullptr,
                         const int* ipar = nullptr);
  //! @brief Append the secant cut of a univariate term through the points
  //! (<a>XL</a>,<a>YL</a>) and (<a>XU</a>,<a>YU</a>), as
  //! (XU-XL)·Y - (YU-YL)·X <= b for a convex term (<a>sense</a>
  //! PolCut<T>::LE) or >= b for a concave one (PolCut<T>::GE): no division,
  //! and both differences are exact over a narrow range. The row is
  //! multiplied by a power of two, which is exact too, when both coefficients
  //! are below 0.5, so that they do not vanish with the range of X -- an LP
  //! solver discards the coefficients under a threshold -- and b is taken
  //! from the end point that leaves both of them on the feasible side
  void add_secant_cut(FFOp* pOp, const PolVar<T>& X, const double XL,
                      const double XU, const PolVar<T>& Y, const double YL,
                      const double YU, const typename PolCut<T>::TYPE sense);
  //! @brief Append cuts for nonlinear univariate using piecewise-linear
  //! approximation
  void add_semilinear_cuts(FFOp* pOp, const PolVar<T>& X, const double& XL,
                           const double& XU, const PolVar<T>& Y,
                           const typename PolCut<T>::TYPE sense, p_dUniv f,
                           const double* rpar = nullptr,
                           const int* ipar    = nullptr);
  //! @brief Append cuts for piecewise-linear function
  void add_semilinear_cuts(FFOp* pOp, unsigned const Nk, PolVar<T> const& X,
                           double const* Xk, PolVar<T> const& Y,
                           double const* Yk,
                           typename PolCut<T>::TYPE const sense,
                           int const type);
  //! @brief Subdivide the range [<a>Xk</a>[0],<a>Xk</a>[<a>Nk</a>-1]] of
  //! <a>X</a> at the breakpoints <a>Xk</a>, with auxiliary variables of
  //! encoding <a>type</a> (0: continuous, 1: binary, 2: SOS2) and the cuts
  //! linking them to <a>X</a>; any former subdivision of <a>X</a> is discarded.
  //! Breakpoints within Options::BREAKPOINT_ATOL and BREAKPOINT_RTOL of one
  //! another or of the bounds are merged. Returns the knots of the
  //! subdivision: the bounds and the breakpoints kept
  std::vector<double> const& add_subdivision(FFOp* pOp, unsigned const Nk,
                                             PolVar<T> const& X,
                                             double const* Xk, int const type);
  //! @brief Append the cut <a>Y</a> (<a>sense</a>) the interpolant of the
  //! values <a>Yk</a> at the knots of the subdivision of <a>X</a> created by
  //! add_subdivision with encoding <a>type</a>
  void add_subdivision_cut(FFOp* pOp, PolVar<T> const& X, PolVar<T> const& Y,
                           double const* Yk,
                           typename PolCut<T>::TYPE const sense,
                           int const type);

  //! @brief Append new relaxation cuts for product term
  //! <a>VarR</a>=<a>Var1</a>*<a>Var2</a>, where either operand is a DAG
  //! variable, an auxiliary variable or a constant
  void append_cuts_TIMES(PolVar<T> const& VarR, PolVar<T> const& Var1,
                         PolVar<T> const& Var2, FFOp* pOp = nullptr);
  //! @brief Append new relaxation cuts for square term
  //! <a>VarR</a>=<a>Var1</a>^2, where the operand is a DAG variable, an
  //! auxiliary variable or a constant
  void append_cuts_SQR(PolVar<T> const& VarR, PolVar<T> const& Var1,
                       FFOp* pOp = nullptr);
  //! @brief Append new relaxation cuts for power term
  //! <a>VarR</a>=<a>Var1</a>^<a>iExp</a>, where the operand is a DAG
  //! variable, an auxiliary variable or a constant. The cuts are linear --
  //! or hold a quadratic term for a square where options.ALLOW_QUAD --
  //! whatever options.ALLOW_NLIN: without an operation of a DAG, nothing
  //! names the function to a solver
  void append_cuts_IPOW(PolVar<T> const& VarR, PolVar<T> const& Var1,
                        int const iExp, FFOp* pOp = nullptr);
  //! @brief Append new relaxation cuts for the Chebyshev polynomial
  //! <a>VarR</a>=T_<a>iOrd</a>(<a>Var1</a>), where the operand is a DAG
  //! variable or an auxiliary variable that ranges over [-1,1], or a
  //! constant; linear cuts whatever options.ALLOW_NLIN (see
  //! append_cuts_IPOW)
  void append_cuts_CHEB(PolVar<T> const& VarR, PolVar<T> const& Var1,
                        unsigned const iOrd, FFOp* pOp = nullptr);
  //! @brief Append new relaxation cuts for multilinear term <a>VarR</a> =
  //! product of <a>vVar</a>, where each operand is a DAG variable, an
  //! auxiliary variable or a constant (an operand whose range is a point is
  //! taken as a constant): the envelopes of the term where the ranges of the
  //! operands are all centred at zero, and otherwise the bilinear envelopes
  //! of a chain of binary products in the order of the operands, with
  //! auxiliary variables for the partial products
  void append_cuts_PROD(PolVar<T> const& VarR,
                        std::vector<PolVar<T>> const& vVar,
                        FFOp* pOp = nullptr);

  //! @brief Erase cut with iterator <a>itcut</a> from set of cuts
  void
  erase_cut(typename t_Cuts::iterator itcut)
  {
    return _Cuts.erase(itcut);
  }
  //! @brief Erase all cuts and auxiliary variables as well as main variable
  //! subdivision
  void
  reset_cuts()
  {
    _reset_vars();
    _erase_aux();
    _erase_cuts();
  }
  //! @brief Erase all cuts
  void
  erase_cuts()
  {
    _erase_cuts();
  }

  //! @brief Insert cuts from other polyhedral image <a>img</a>
  void insert_cuts(PolImg<T> const* img,
                   std::map<PolVar<T> const*, PolVar<T>, lt_PolVar<T>>& POLMap);

  //! @brief Append relaxation cuts for the <a>ndep</a> dependents in
  //! <a>pdep</a>
  void generate_cuts(std::vector<PolVar<T>> const& vdep,
                     const bool reset = false);
  //! @brief Append relaxation cuts for the <a>ndep</a> dependents in
  //! <a>pdep</a>
  void generate_cuts(const unsigned ndep, const PolVar<T>* pdep,
                     const bool reset = false);
  //! @brief Append relaxation cuts for selected dependents in <a>vdep</a>
  //! indexed by <a>ndxdep</a>
  void generate_cuts(const std::set<unsigned>& ndxdep,
                     std::vector<PolVar<T>> const& vdep,
                     const bool reset = false);
  //! @brief Append relaxation cuts for the dependents in the map <a>mdep</a>
  template <typename KEY, typename COMP>
  void generate_cuts(std::map<KEY, PolVar<T>, COMP> const& mdep,
                     const bool reset = false);
};

template <typename T>
inline PolVar<T>*
PolImg<T>::_append_var(FFVar const* var, T const& range, const bool cont)
{
  auto itVar = _Vars.find(var->id());
  if (itVar != _Vars.end())
  {
    itVar->second->_update(range);
    itVar->second->_update(cont);
    return itVar->second;
  }
  PolVar<T>* pVar = new PolVar<T>;
  pVar->_set(this, *var, range, cont, _Vars.size());
  _Vars.insert(std::make_pair(var->id(), pVar));
  return pVar;
}

template <typename T>
inline PolVar<T>*
PolImg<T>::_update_var(FFVar const* var, const bool cont)
{
  auto itVar = _Vars.find(var->id());
  if (itVar != _Vars.end())
  {
    itVar->second->_update(cont);
    return itVar->second;
  }
  return nullptr;
}

template <typename T>
inline PolVar<T>*
PolImg<T>::_update_var(FFVar const* var, T const& range)
{
  auto itVar = _Vars.find(var->id());
  if (itVar != _Vars.end())
  {
    itVar->second->_update(range);
    return itVar->second;
  }
  return nullptr;
}

template <typename T>
inline void
PolImg<T>::_erase_vars()
{
  for (auto& [key, pv] : _Vars) delete pv;
  _Vars.clear();
}

template <typename T>
inline void
PolImg<T>::_reset_vars()
{
  for (auto& [key, pv] : _Vars)
  {
    pv->reset_subdiv();
    pv->reset_cuts();
  }
}

template <typename T>
inline PolVar<T>*
PolImg<T>::_append_aux(const T& range, const bool cont)
{
  PolVar<T>* pAux = new PolVar<T>;
  pAux->_set(this, range, cont, _Aux.size());
  _Aux.push_back(pAux);
  return pAux;
}

template <typename T>
inline void
PolImg<T>::_erase_aux()
{
  for (auto pv : _Aux) delete pv;
  _Aux.clear();
}

template <typename T>
inline PolVar<T> const*
PolImg<T>::_find_operand(PolVar<T> const& Var, double& cst) const
{
  // Constant operand, either auxiliary or in DAG
  if (Var._id.first == PolVar<T>::AUXCST)
  {
    cst = Var._cst.val();
    return nullptr;
  }
  if (Var._var && Var._var->cst())
  {
    cst = Var._var->num().val();
    return nullptr;
  }

  // Variable operand must participate in this polytopic image
  if (Var._img != this) throw Exceptions(Exceptions::ENVMIS);
  if (Var._var)
  {
    auto itVar = _Vars.find(Var._var->id());
    if (itVar == _Vars.end()) throw Exceptions(Exceptions::ENVMIS);
    return itVar->second;
  }
  if (Var._id.second >= _Aux.size()) throw Exceptions(Exceptions::ENVMIS);
  return _Aux[Var._id.second];
}

template <typename T>
inline PolLQExpr<T>*
PolImg<T>::_append_LQ(const PolVar<T>* varR)
{
  PolLQExpr<T>* pLQ = new PolLQExpr<T>(varR);
  _LQExpr.push_back(pLQ);
  return pLQ;
}

template <typename T>
inline void
PolImg<T>::_erase_LQ()
{
  for (auto pl : _LQExpr) delete pl;
  _LQExpr.clear();
}

template <typename T>
inline void
PolImg<T>::_erase_cuts()
{
  // Destroy each PolCut in place (releases its internal vector storage) then
  // bulk-return all pool slabs to the upstream resource in a single call.
  for (auto pCut : _Cuts) _delete_cut(pCut);
  _Cuts.clear();
  _cut_pool.release();
}

template <typename T>
inline void
PolImg<T>::_erase_cuts(FFOp* op)
{
  auto itc = _Cuts.begin();
  while (itc != _Cuts.end())
  {
    auto itp = itc;
    ++itc;
    if ((*itp)->op() == op)
    {
      _delete_cut(*itp);
      _Cuts.erase(itp);
    }
  }
}

template <typename T>
inline void
PolImg<T>::insert_cuts(
    PolImg<T> const* img,
    std::map<PolVar<T> const*, PolVar<T>, lt_PolVar<T>>& POLMap)
{
  for (auto const& pCutRef : img->_Cuts)
  {
    PolCut<T>* pCut = _new_cut(this, pCutRef, POLMap);
    // A variable mapped onto a constant leaves a term in the right-hand side
    pCut->fold();
    _Cuts.insert(pCut);
  }
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const PolVar<T>& X1)
{
  PolCut<T>* pCut = _new_cut(op, X1);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const PolVar<T>& X1, const PolVar<T>& X2)
{
  PolCut<T>* pCut = _new_cut(op, X1, X2);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const PolVar<T>& X1, const PolVar<T>& X2,
                   const PolVar<T>& X3)
{
  PolCut<T>* pCut = _new_cut(op, X1, X2, X3);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const PolVar<T>& X1, unsigned const n,
                   const PolVar<T>* X)
{
  PolCut<T>* pCut = _new_cut(op, X1, n, X);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const PolVar<T>& X1, const PolVar<T>& X2,
                   const double X3)
{
  PolCut<T>* pCut = _new_cut(op, X1, X2, X3);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b)
{
  PolCut<T>* pCut = _new_cut(op, type, b);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const PolVar<T>& X1, const double a1)
{
  PolCut<T>* pCut = _new_cut(op, type, b, X1, a1);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const PolVar<T>& X1, const double a1,
                   const PolVar<T>& X2, const double a2)
{
  PolCut<T>* pCut = _new_cut(op, type, b, X1, a1, X2, a2);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const PolVar<T>& X1, const double a1,
                   const PolVar<T>& X2, const double a2, const PolVar<T>& X3,
                   const double a3)
{
  PolCut<T>* pCut = _new_cut(op, type, b, X1, a1, X2, a2, X3, a3);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const PolVar<T>& X1, const double a1,
                   const PolVar<T>& X2, const double a2, const PolVar<T>& X3,
                   const double a3, const PolVar<T>& X4, const double a4)
{
  PolCut<T>* pCut = _new_cut(op, type, b, X1, a1, X2, a2, X3, a3, X4, a4);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const unsigned n, const PolVar<T>* X,
                   const double* a)
{
  // if( !n ) throw Exceptions( Exceptions::INTERNAL );
  PolCut<T>* pCut = _new_cut(op, type, b, n, X, a);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const unsigned n, const PolVar<T>* X,
                   const double a)
{
  // if( !n ) throw Exceptions( Exceptions::INTERNAL );
  PolCut<T>* pCut = _new_cut(op, type, b, n, X, a);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const std::set<unsigned>& ndx,
                   const PolVar<T>* X, const double* a)
{
  PolCut<T>* pCut = _new_cut(op, type, b, ndx, X, a);
  return _Cuts.insert(pCut);
}

template <typename T>
template <typename KEY, typename COMP>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const std::map<KEY, PolVar<T>, COMP>& X,
                   const std::map<KEY, double, COMP>& a)
{
  PolCut<T>* pCut = _new_cut(op, type, b, X, a);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const unsigned n, const PolVar<T>* X,
                   const double* a, const PolVar<T>& X1, const double a1)
{
  // if( !n ) throw Exceptions( Exceptions::INTERNAL );
  PolCut<T>* pCut = _new_cut(op, type, b, n, X, a, X1, a1);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const unsigned n, const PolVar<T>* X,
                   const double a, const PolVar<T>& X1, const double a1)
{
  // if( !n ) throw Exceptions( Exceptions::INTERNAL );
  PolCut<T>* pCut = _new_cut(op, type, b, n, X, a, X1, a1);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const unsigned n, const PolVar<T>* X,
                   const double* a, const PolVar<T>& X1, const double a1,
                   const PolVar<T>& X2, const double a2)
{
  // if( !n ) throw Exceptions( Exceptions::INTERNAL );
  PolCut<T>* pCut = _new_cut(op, type, b, n, X, a, X1, a1, X2, a2);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const unsigned n, const PolVar<T>* X,
                   const double* a, const PolVar<T>& X1, const double a1,
                   const PolVar<T>& X2, const double a2, const PolVar<T>& X3,
                   const double a3)
{
  // if( !n ) throw Exceptions( Exceptions::INTERNAL );
  PolCut<T>* pCut = _new_cut(op, type, b, n, X, a, X1, a1, X2, a2, X3, a3);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const std::set<unsigned>& ndx,
                   const PolVar<T>* X, const double* a, const PolVar<T>& X1,
                   const double a1)
{
  PolCut<T>* pCut = _new_cut(op, type, b, ndx, X, a, X1, a1);
  return _Cuts.insert(pCut);
}

template <typename T>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const std::set<unsigned>& ndx,
                   const PolVar<T>* X, const double& a, const PolVar<T>& X1,
                   const double a1)
{
  PolCut<T>* pCut = _new_cut(op, type, b, ndx, X, a, X1, a1);
  return _Cuts.insert(pCut);
}

template <typename T>
template <typename KEY, typename COMP>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const std::map<KEY, PolVar<T>, COMP>& X,
                   const std::map<KEY, double, COMP>& a, const PolVar<T>& X1,
                   const double a1)
{
  PolCut<T>* pCut = _new_cut(op, type, b, X, a, X1, a1);
  return _Cuts.insert(pCut);
}

template <typename T>
template <typename KEY, typename COMP>
inline typename PolImg<T>::t_Cuts::iterator
PolImg<T>::add_cut(FFOp const* op, const typename PolCut<T>::TYPE type,
                   const double b, const std::map<KEY, PolVar<T>, COMP>& X,
                   const std::map<KEY, double, COMP>& a, const PolVar<T>& X1,
                   const double a1, const PolVar<T>& X2, const double a2)
{
  PolCut<T>* pCut = _new_cut(op, type, b, X, a, X1, a1, X2, a2);
  return _Cuts.insert(pCut);
}

template <typename T>
inline std::ostream&
operator<<(std::ostream& out, const PolImg<T>& P)
{
  out << (P._Vars.empty() ? "\nNO VARIABLE\n" : "\nVARIABLES:\n");
  for (auto itv = P._Vars.begin(); itv != P._Vars.end(); ++itv)
  {
    out << "  " << itv->second->name() << "\t in " << itv->second->range()
        << "\t (DAG: " << itv->second->var() << ")";
    // if( (*itv)->_Op ) out << "\t:= " << *(*itv)->_Op;
    out << std::endl;
  }
  out << (P._Aux.empty() ? "\nNO AUXILIARY\n" : "\nAUXILIARIES:\n");
  for (auto pv : P._Aux)
  {
    out << "  " << pv->name() << "\t in " << pv->range();
    out << std::endl;
  }

  out << (P._Cuts.empty() ? "\nNO CUT\n" : "\nCUTS:\n");
  for (auto itc = P._Cuts.begin(); itc != P._Cuts.end(); ++itc)
    out << " " << **itc << std::endl;
  return out;
}

template <typename T>
inline PolVar<T>
operator^(const PolVar<T>& Var1, const PolVar<T>& Var2)
{
  if (Var1._img && Var2._img && Var1._img != Var2._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = Var1._img ? Var1._img : Var2._img;
  FFBase* dag    = Var1._var->cst() ? Var2._var->dag() : Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  T IVarR;
  if (!Op<T>::inter(IVarR, Var1._range, Var2._range))
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::INTER);
  PolVar<T>* pVarR = img->_append_var(pFFVarR, IVarR, true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_INTER(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2)
{
  if (pVar1->cst())
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, pVar1->num().val(), *VarR,
            1.);
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1.);
  }
  if (pVar2->cst())
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, pVar2->num().val(), *VarR,
            1.);
  else
  {
    auto itVar2 = _Vars.find(pVar2->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar2->second, -1.);
  }
}

template <typename T>
inline PolVar<T>
operator+(const PolVar<T>& Var1, const double Cst2)
{
  PolImg<T>* img = Var1._img;
  FFBase* dag    = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR   = dag->curOp()->varout[0];
  PolVar<T>* pVarR = img->_append_var(pFFVarR, Var1.range() + Cst2, true);
  return *pVarR;
}

template <typename T>
inline PolVar<T>
operator+(const PolVar<T>& Var1, const PolVar<T>& Var2)
{
  if (Var1._img && Var2._img && Var1._img != Var2._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = Var1._img ? Var1._img : Var2._img;
  FFBase* dag    = Var1._var->cst() ? Var2._var->dag() : Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      img->_append_var(pFFVarR, Var1.range() + Var2.range(), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_PLUS(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2)
{
  if (pVar1->cst() && pVar2->cst())
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            pVar1->num().val() + pVar2->num().val(), *VarR, 1.);
  else if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, pVar2->num().val(), *VarR,
            1., *itVar1->second, -1.);
  }
  else if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, pVar1->num().val(), *VarR,
            1., *itVar2->second, -1.);
  }
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1., *itVar2->second, -1.);
  }
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_PLUS(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                        FFVar* pVar2)
{
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst() && pVar2->cst())
    pLQ->substitute(VarR, pVar1->num().val() + pVar2->num().val());
  else if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    pLQ->substitute(VarR, 1., itVar1->second, pVar2->num().val());
  }
  else if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    pLQ->substitute(VarR, 1., itVar2->second, pVar1->num().val());
  }
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    pLQ->substitute(VarR, 1., itVar1->second, 1., itVar2->second);
  }
  return true;
}

template <typename T>
inline PolVar<T>
operator-(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  PolImg<T>* img   = Var1._img;
  FFVar* pFFVarR   = dag->curOp()->varout[0];
  PolVar<T>* pVarR = img->_append_var(pFFVarR, -Var1.range(), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_NEG(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, -pVar1->num().val(),
            *VarR, 1.);
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, 1.);
  }
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_NEG(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1)
{
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst())
    pLQ->substitute(VarR, -pVar1->num().val());
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    pLQ->substitute(VarR, -1., itVar1->second);
  }
  return true;
}

template <typename T>
inline PolVar<T>
operator-(const PolVar<T>& Var1, const PolVar<T>& Var2)
{
  if (Var1._img && Var2._img && Var1._img != Var2._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = Var1._img ? Var1._img : Var2._img;
  FFBase* dag    = Var1._var->cst() ? Var2._var->dag() : Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      img->_append_var(pFFVarR, Var1.range() - Var2.range(), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_MINUS(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2)
{
  if (pVar1->cst() && pVar2->cst())
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            pVar1->num().val() - pVar2->num().val(), *VarR, 1.);
  else if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, -pVar2->num().val(),
            *VarR, 1., *itVar1->second, -1.);
  }
  else if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, pVar1->num().val(), *VarR,
            1., *itVar2->second, 1.);
  }
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1., *itVar2->second, 1.);
  }
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_MINUS(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR,
                         FFVar* pVar1, FFVar* pVar2)
{
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst() && pVar2->cst())
    pLQ->substitute(VarR, pVar1->num().val() - pVar2->num().val());
  else if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    pLQ->substitute(VarR, 1., itVar1->second, -pVar2->num().val());
  }
  else if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    pLQ->substitute(VarR, -1., itVar2->second, pVar1->num().val());
  }
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    pLQ->substitute(VarR, 1., itVar1->second, -1., itVar2->second);
  }
  return true;
}

template <typename T>
inline PolVar<T>
operator*(const PolVar<T>& Var1, const double Cst2)
{
  PolImg<T>* img = Var1._img;
  FFBase* dag    = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR   = dag->curOp()->varout[0];
  PolVar<T>* pVarR = img->_append_var(pFFVarR, Var1.range() * Cst2, true);
  return *pVarR;
}

template <typename T>
inline PolVar<T>
operator*(const PolVar<T>& Var1, const PolVar<T>& Var2)
{
  if (Var1._img && Var2._img && Var1._img != Var2._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = Var1._img ? Var1._img : Var2._img;
  FFBase* dag    = Var1._var->cst() ? Var2._var->dag() : Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      img->_append_var(pFFVarR, Var1.range() * Var2.range(),
                       Var1.discr() && Var2.discr() ? false : true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_TIMES(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2,
                           FFOp* pOp)
{
  assert(VarR && pVar1 && pVar2);
  if (pVar1->cst() && pVar2->cst())
    add_cut(pOp, PolCut<T>::EQ, pVar1->num().val() * pVar2->num().val(), *VarR,
            1.);

  else if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    assert(itVar1 != _Vars.end());
    add_cut(pOp, PolCut<T>::EQ, 0., *VarR, 1., *itVar1->second,
            -pVar2->num().val());
  }

  else if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    assert(itVar2 != _Vars.end());
    add_cut(pOp, PolCut<T>::EQ, 0., *VarR, 1., *itVar2->second,
            -pVar1->num().val());
  }

  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    assert(itVar1 != _Vars.end() && itVar2 != _Vars.end());
    _add_cuts_TIMES(VarR, itVar1->second, itVar2->second, pOp);
  }
}

template <typename T>
inline void
PolImg<T>::_add_cuts_TIMES(const PolVar<T>* VarR, const PolVar<T>* Var1,
                           const PolVar<T>* Var2, FFOp* pOp)
{
  assert(VarR && Var1 && Var2);
  if (options.ALLOW_QUAD)
  {
    auto itCut = add_cut(pOp, PolCut<T>::EQ, 0., *VarR, -1.);
    (*itCut)->append(*Var1, *Var2, 1.);
  }

  else
  {
#ifndef MC__POLIMG_PWMCCORMICK_1D
    if (options.BREAKPOINT_TYPE == Options::NONE ||
        !_pwmccormick_cuts(
            pOp, *Var1, Op<T>::l(Var1->_range), Op<T>::u(Var1->_range), *Var2,
            Op<T>::l(Var2->_range), Op<T>::u(Var2->_range), *VarR))
    {
      add_cut(pOp, PolCut<T>::GE,
              -Op<T>::u(Var1->_range) * Op<T>::u(Var2->_range), *VarR, 1.,
              *Var1, -Op<T>::u(Var2->_range), *Var2, -Op<T>::u(Var1->_range));
      add_cut(pOp, PolCut<T>::GE,
              -Op<T>::l(Var1->_range) * Op<T>::l(Var2->_range), *VarR, 1.,
              *Var1, -Op<T>::l(Var2->_range), *Var2, -Op<T>::l(Var1->_range));
      add_cut(pOp, PolCut<T>::LE,
              -Op<T>::u(Var1->_range) * Op<T>::l(Var2->_range), *VarR, 1.,
              *Var1, -Op<T>::l(Var2->_range), *Var2, -Op<T>::u(Var1->_range));
      add_cut(pOp, PolCut<T>::LE,
              -Op<T>::l(Var1->_range) * Op<T>::u(Var2->_range), *VarR, 1.,
              *Var1, -Op<T>::u(Var2->_range), *Var2, -Op<T>::l(Var1->_range));
    }
#else
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS1 =
            Var1->create_subdiv(Op<T>::l(Var1->_range), Op<T>::u(Var1->_range))
                .size();
        if (NKNOTS1 > 2)
          _pwmccormick_cuts(
              pOp, *Var1, Op<T>::l(Var1->_range), Op<T>::u(Var1->_range), *Var2,
              Op<T>::l(Var2->_range), Op<T>::u(Var2->_range), *VarR);
        const unsigned NKNOTS2 =
            Var2->create_subdiv(Op<T>::l(Var2->_range), Op<T>::u(Var2->_range))
                .size();
        if (NKNOTS2 > 2)
          _pwmccormick_cuts(
              pOp, *Var2, Op<T>::l(Var2->_range), Op<T>::u(Var2->_range), *Var1,
              Op<T>::l(Var1->_range), Op<T>::u(Var1->_range), *VarR);
        if (NKNOTS1 > 2 || NKNOTS2 > 2)
          break;  // The standard McCormick cuts are implied
      }
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::NONE:
      default:
        add_cut(pOp, PolCut<T>::GE,
                -Op<T>::u(Var1->_range) * Op<T>::u(Var2->_range), *VarR, 1.,
                *Var1, -Op<T>::u(Var2->_range), *Var2, -Op<T>::u(Var1->_range));
        add_cut(pOp, PolCut<T>::GE,
                -Op<T>::l(Var1->_range) * Op<T>::l(Var2->_range), *VarR, 1.,
                *Var1, -Op<T>::l(Var2->_range), *Var2, -Op<T>::l(Var1->_range));
        add_cut(pOp, PolCut<T>::LE,
                -Op<T>::u(Var1->_range) * Op<T>::l(Var2->_range), *VarR, 1.,
                *Var1, -Op<T>::l(Var2->_range), *Var2, -Op<T>::u(Var1->_range));
        add_cut(pOp, PolCut<T>::LE,
                -Op<T>::l(Var1->_range) * Op<T>::u(Var2->_range), *VarR, 1.,
                *Var1, -Op<T>::u(Var2->_range), *Var2, -Op<T>::l(Var1->_range));
    }
#endif
  }
}

template <typename T>
inline void
PolImg<T>::_add_cuts_TIMES(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2)
{
  return _add_cuts_TIMES(VarR, pVar1, pVar2, VarR->_var->opdef().first);
}

template <typename T>
inline void
PolImg<T>::append_cuts_TIMES(PolVar<T> const& VarR, PolVar<T> const& Var1,
                             PolVar<T> const& Var2, FFOp* pOp)
{
  double cst1 = 0., cst2 = 0.;
  PolVar<T> const* pVar1 = _find_operand(Var1, cst1);
  PolVar<T> const* pVar2 = _find_operand(Var2, cst2);

  if (!pVar1 && !pVar2)
    add_cut(pOp, PolCut<T>::EQ, cst1 * cst2, VarR, 1.);
  else if (!pVar2)
    add_cut(pOp, PolCut<T>::EQ, 0., VarR, 1., *pVar1, -cst2);
  else if (!pVar1)
    add_cut(pOp, PolCut<T>::EQ, 0., VarR, 1., *pVar2, -cst1);
  else
    _add_cuts_TIMES(&VarR, pVar1, pVar2, pOp);
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_TIMES(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR,
                         FFVar* pVar1, FFVar* pVar2)
{
  if (!options.ALLOW_QUAD && !pVar1->cst() && !pVar2->cst()) return false;
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst() && pVar2->cst())
    pLQ->substitute(VarR, pVar1->num().val() * pVar2->num().val());
  else if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    pLQ->substitute(VarR, pVar2->num().val(), itVar1->second);
  }
  else if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    pLQ->substitute(VarR, pVar1->num().val(), itVar2->second);
  }
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    pLQ->substitute(VarR, 1., itVar1->second, itVar2->second);
  }
  return true;
}

template <typename T>
inline PolVar<T>
operator/(const double Cst1, const PolVar<T>& Var2)
{
  PolImg<T>* img = Var2._img;
  FFBase* dag    = Var2._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR   = dag->curOp()->varout[0];
  PolVar<T>* pVarR = img->_append_var(pFFVarR, Cst1 / Var2.range(), true);
  return *pVarR;
}

template <typename T>
inline PolVar<T>
operator/(const PolVar<T>& Var1, const PolVar<T>& Var2)
{
  if (Var1._img && Var2._img && Var1._img != Var2._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = Var1._img ? Var1._img : Var2._img;
  FFBase* dag    = Var1._var->cst() ? Var2._var->dag() : Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      img->_append_var(pFFVarR, Var1.range() / Var2.range(), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_DIV(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2)
{
  if (pVar1->cst() && pVar2->cst())
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, pVar1->num().val(), *VarR,
            pVar2->num().val());

  else if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR,
            pVar2->num().val(), *itVar1->second, -1.);
  }

  else if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    double Cst1 = pVar1->num().val();
    struct loc
    {
      static std::pair<double, double>
      scalinv(const double x, const double* rusr, const int* iusr)
      {
        return std::make_pair(*rusr / x, -*rusr / (x * x));
      }
    };
    // -- No relax Case
    if (options.ALLOW_QUAD)
    {
      assert(itVar2 != _Vars.end());
      auto itCut = add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, Cst1);
      (*itCut)->append(*VarR, *itVar2->second, 1.);
    }
    // -- Unbounded Case: zero in the range of the denominator, no cut (the
    //    cuts below are those of a range of one sign, which would exclude the
    //    graph of the quotient)
    else if (_has_zero(itVar2->second->_range))
      return;
    // -- Convex Case
    else if ((pVar1->num().val() >= 0. &&
              Op<T>::l(itVar2->second->_range) > 0.) ||
             (pVar1->num().val() <= 0. &&
              Op<T>::u(itVar2->second->_range) < 0.))
    {
      add_semilinear_cuts(VarR->_var->opdef().first, *itVar2->second,
                          Op<T>::l(itVar2->second->_range),
                          Op<T>::u(itVar2->second->_range), *VarR,
                          PolCut<T>::LE, loc::scalinv, &Cst1, 0);
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar2->second,
                        Op<T>::l(itVar2->second->_range),
                        Op<T>::u(itVar2->second->_range), *VarR,
                        Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                        PolCut<T>::GE, loc::scalinv, &Cst1, 0);
    }
    // -- Concave Case
    else
    {
      add_semilinear_cuts(VarR->_var->opdef().first, *itVar2->second,
                          Op<T>::l(itVar2->second->_range),
                          Op<T>::u(itVar2->second->_range), *VarR,
                          PolCut<T>::GE, loc::scalinv, &Cst1, 0);
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar2->second,
                        Op<T>::l(itVar2->second->_range),
                        Op<T>::u(itVar2->second->_range), *VarR,
                        Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                        PolCut<T>::LE, loc::scalinv, &Cst1, 0);
    }
  }

  else if (options.ALLOW_QUAD)
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    assert(itVar1 != _Vars.end() && itVar2 != _Vars.end());
    auto itCut = add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0.,
                         *itVar1->second, -1.);
    (*itCut)->append(*VarR, *itVar2->second, 1.);
  }

  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    auto itVar2 = _Vars.find(pVar2->id());
    // Zero in the range of the denominator: the range of the quotient is
    // unbounded, no cut (those of its product with the denominator would have
    // coefficients that are not finite)
    if (_has_zero(itVar2->second->_range)) return;
#ifndef MC__POLIMG_PWMCCORMICK_1D
    if (options.BREAKPOINT_TYPE == Options::NONE ||
        !_pwmccormick_cuts(VarR->_var->opdef().first, *VarR,
                           Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                           *itVar2->second, Op<T>::l(itVar2->second->_range),
                           Op<T>::u(itVar2->second->_range), *itVar1->second))
    {
      add_cut(VarR->_var->opdef().first, PolCut<T>::GE,
              -Op<T>::u(VarR->_range) * Op<T>::u(itVar2->second->_range),
              *itVar1->second, 1., *VarR, -Op<T>::u(itVar2->second->_range),
              *itVar2->second, -Op<T>::u(VarR->_range));
      add_cut(VarR->_var->opdef().first, PolCut<T>::GE,
              -Op<T>::l(VarR->_range) * Op<T>::l(itVar2->second->_range),
              *itVar1->second, 1., *VarR, -Op<T>::l(itVar2->second->_range),
              *itVar2->second, -Op<T>::l(VarR->_range));
      add_cut(VarR->_var->opdef().first, PolCut<T>::LE,
              -Op<T>::u(VarR->_range) * Op<T>::l(itVar2->second->_range),
              *itVar1->second, 1., *VarR, -Op<T>::l(itVar2->second->_range),
              *itVar2->second, -Op<T>::u(VarR->_range));
      add_cut(VarR->_var->opdef().first, PolCut<T>::LE,
              -Op<T>::l(VarR->_range) * Op<T>::u(itVar2->second->_range),
              *itVar1->second, 1., *VarR, -Op<T>::u(itVar2->second->_range),
              *itVar2->second, -Op<T>::l(VarR->_range));
    }
#else
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTSR =
            VarR->create_subdiv(Op<T>::l(VarR->_range), Op<T>::u(VarR->_range))
                .size();
        if (NKNOTSR > 2)
          _pwmccormick_cuts(VarR->_var->opdef().first, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            *itVar2->second, Op<T>::l(itVar2->second->_range),
                            Op<T>::u(itVar2->second->_range), *itVar1->second);
        const unsigned NKNOTS2 =
            itVar2->second
                ->create_subdiv(Op<T>::l(itVar2->second->_range),
                                Op<T>::u(itVar2->second->_range))
                .size();
        if (NKNOTS2 > 2)
          _pwmccormick_cuts(VarR->_var->opdef().first, *itVar2->second,
                            Op<T>::l(itVar2->second->_range),
                            Op<T>::u(itVar2->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            *itVar1->second);
        if (NKNOTSR > 2 || NKNOTS2 > 2)
          break;  // The standard McCormick cuts are implied
      }
      case PolImg<T>::Options::NONE:
      case PolImg<T>::Options::CONT:
      default:
        add_cut(VarR->_var->opdef().first, PolCut<T>::GE,
                -Op<T>::u(VarR->_range) * Op<T>::u(itVar2->second->_range),
                *itVar1->second, 1., *VarR, -Op<T>::u(itVar2->second->_range),
                *itVar2->second, -Op<T>::u(VarR->_range));
        add_cut(VarR->_var->opdef().first, PolCut<T>::GE,
                -Op<T>::l(VarR->_range) * Op<T>::l(itVar2->second->_range),
                *itVar1->second, 1., *VarR, -Op<T>::l(itVar2->second->_range),
                *itVar2->second, -Op<T>::l(VarR->_range));
        add_cut(VarR->_var->opdef().first, PolCut<T>::LE,
                -Op<T>::u(VarR->_range) * Op<T>::l(itVar2->second->_range),
                *itVar1->second, 1., *VarR, -Op<T>::l(itVar2->second->_range),
                *itVar2->second, -Op<T>::u(VarR->_range));
        add_cut(VarR->_var->opdef().first, PolCut<T>::LE,
                -Op<T>::l(VarR->_range) * Op<T>::u(itVar2->second->_range),
                *itVar1->second, 1., *VarR, -Op<T>::u(itVar2->second->_range),
                *itVar2->second, -Op<T>::l(VarR->_range));
    }
#endif
  }
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_DIV(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                       FFVar* pVar2)
{
  if (!pVar2->cst()) return false;
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst())
    pLQ->substitute(VarR, pVar1->num().val() / pVar2->num().val());
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    pLQ->substitute(VarR, 1. / pVar2->num().val(), itVar1->second);
  }
  return true;
}

template <typename T>
inline std::pair<double, double>
PolImg<T>::_distmax(p_dUniv f, const double xL, const double xU,
                    const double* rpar, const int* ipar) const
{
  std::pair<double, double> fL = f(xL, rpar, ipar), fU = f(xU, rpar, ipar);
  double Ddf = fU.second - fL.second,
         Adf = std::max(std::fabs(fL.second), std::fabs(fU.second));

  double xmid = 0.5 * (xL + xU);
  double xmax =
      (std::fabs(Ddf) - Adf * options.FRACTIONAL_RTOL > options.FRACTIONAL_ATOL
           ? (fU.second * xU - fL.second * xL - fU.first + fL.first) / Ddf
           : xmid);
  std::pair<double, double> fmax = f(xmax, rpar, ipar);
  double dmax = std::fabs(fmax.first - fL.second * (xmax - xL) - fL.first);

  switch (options.SANDWICH_RULE)
  {
    case Options::BISECT:
      return std::make_pair(xmid, dmax);
    case Options::MAXERR:
    default:
      return std::make_pair(xmax, dmax);
  }
}

template <typename T>
inline void
PolImg<T>::add_sandwich_cuts(FFOp* pOp, const PolVar<T>& X, const double& XL,
                             const double& XU, const PolVar<T>& Y,
                             const double& YL, const double& YU,
                             const typename PolCut<T>::TYPE sense, p_dUniv f,
                             const double* rpar, const int* ipar)
{
  t_OA OA;
  unsigned NBCUTS = 0;
  // Breakpoints of X in the range, and points of the linearization cuts
  // (options.SANDWICH_ADDBKPT)
  std::vector<double> XBKPT, XLIN;

  switch (options.BREAKPOINT_TYPE)
  {
    // OA cuts @xL,xU + @breakpoints
    case Options::CONT:
    case Options::BIN:
    case Options::SOS2:
    {
      // Knots: XL, XU and the breakpoints of X in between. The subdivision of the variable
      // (create_subdiv) is not used here: it is kept from its first call, spans the range
      // given then, and is shared by all the operations on that variable, whereas [XL,XU]
      // may be a part of the range only, e.g. the convex part of a convexo-concave function
      std::vector<double> XKNOT(1, XL);
      for (auto it = X.breakpts().upper_bound(XL);
           it != X.breakpts().end() && *it < XU; ++it)
        XKNOT.push_back(*it);
      XKNOT.push_back(XU);
      const unsigned NKNOTS = XKNOT.size();
      // Cuts at the breakpoints after those over the range, which are made
      // as without breakpoints
      if (NKNOTS > 2 && options.SANDWICH_ADDBKPT)
        XBKPT.assign(XKNOT.begin() + 1, XKNOT.end() - 1);
      else if (NKNOTS > 2)
      {
        for (; NBCUTS < NKNOTS; NBCUTS++)
        {
          add_linearization_cut(pOp, XKNOT[NBCUTS], X, XL, XU, Y, YL, YU, sense,
                                f, rpar, ipar);
          if (!NBCUTS) continue;
          std::pair<double, double> worst =
              _distmax(f, XKNOT[NBCUTS - 1], XKNOT[NBCUTS], rpar, ipar);
          OA.push(OAsub(XKNOT[NBCUTS - 1], XKNOT[NBCUTS], worst.first,
                        worst.second));
#ifdef MC__POLIMG_DEBUG_SANDWICH
          std::cerr << OA.top() << std::endl;
#endif
        }
        break;
      }
    }

    // OA cuts @xL,xU only
    case Options::NONE:
    default:
    {
      add_linearization_cut(pOp, XL, X, XL, XU, Y, YL, YU, sense, f, rpar,
                            ipar);
      if (mc::isequal(XL, XU)) return;
      add_linearization_cut(pOp, XU, X, XL, XU, Y, YL, YU, sense, f, rpar,
                            ipar);
      NBCUTS += 2;
      if (!XBKPT.empty()) XLIN = {XL, XU};
      std::pair<double, double> worst = _distmax(f, XL, XU, rpar, ipar);
      OA.push(OAsub(XL, XU, worst.first, worst.second));
#ifdef MC__POLIMG_DEBUG_SANDWICH
      std::cerr << OA.top() << std::endl;
#endif
      break;
    }
  }

  const double dtol =
      options.SANDWICH_ATOL +
      options.SANDWICH_RTOL * std::max(std::fabs(YL), std::fabs(YU));
#ifdef MC__POLIMG_DEBUG_SANDWICH
  std::cerr << "DTOL: " << dtol << std::endl;
  std::cerr << OA.top() << std::endl;
#endif

  // OA cut @xM
  while (OA.top().gap() > dtol &&
         (!options.SANDWICH_MAXCUT || NBCUTS < options.SANDWICH_MAXCUT))
  {
    // x - y/exp(xref) <= xref - 1, @xref=xmax
    add_linearization_cut(pOp, OA.top().xM(), X, OA.top().xL(), OA.top().xU(),
                          Y, YL, YU, sense, f, rpar, ipar);
    NBCUTS++;
    if (!XBKPT.empty()) XLIN.push_back(OA.top().xM());
    std::pair<double, double> worst =
        _distmax(f, OA.top().xL(), OA.top().xM(), rpar, ipar);
    OA.push(OAsub(OA.top().xL(), OA.top().xM(), worst.first, worst.second));
#ifdef MC__POLIMG_DEBUG_SANDWICH
    std::cerr << "  Pushed: "
              << FPOuter(OA.top().xL(), OA.top().xM(), worst.first,
                         worst.second)
              << std::endl;
#endif
    worst = _distmax(f, OA.top().xM(), OA.top().xU(), rpar, ipar);
    OA.push(OAsub(OA.top().xM(), OA.top().xU(), worst.first, worst.second));
#ifdef MC__POLIMG_DEBUG_SANDWICH
    std::cerr << "  Pushed: "
              << FPOuter(OA.top().xM(), OA.top().xU(), worst.first,
                         worst.second)
              << std::endl;
#endif
    OA.pop();
#ifdef MC__POLIMG_DEBUG_SANDWICH
    std::cerr << OA.top() << std::endl;
#endif
  }
#ifdef MC__POLIMG_DEBUG_SANDWICH
  std::cerr << "NBCUTS: " << NBCUTS << std::endl;
#endif

  // OA cuts @breakpoints, where there is none yet
  for (double const xbkpt : XBKPT)
  {
    bool isnew = true;
    for (double const xlin : XLIN)
      if (mc::isequal(xbkpt, xlin, options.BREAKPOINT_ATOL,
                      options.BREAKPOINT_RTOL))
      {
        isnew = false;
        break;
      }
    if (isnew)
      add_linearization_cut(pOp, xbkpt, X, XL, XU, Y, YL, YU, sense, f, rpar,
                            ipar);
  }
}

template <typename T>
inline void
PolImg<T>::add_linearization_cut(FFOp* pOp, const double Xref,
                                 const PolVar<T>& X, const double& XL,
                                 const double& XU, const PolVar<T>& Y,
                                 const double& YL, const double& YU,
                                 const typename PolCut<T>::TYPE sense,
                                 p_dUniv f, const double* rpar, const int* ipar)
{
  // sense: f convex -> PolCut<T>::GE - f concave -> PolCut<T>::LE
  // Y - f'(Xref)·X >= f(Xref) - f'(Xref)·Xref
  const std::pair<double, double> Fref = f(Xref, rpar, ipar);
  // No cut at a point where the function or its slope is not finite -- x^p with
  // 0<p<1 or x*log(x) at 0: the tangent there is vertical, and the bound of X
  // already holds what the cut would
  if (!std::isfinite(Fref.first) || !std::isfinite(Fref.second)) return;
  add_cut(pOp, sense, Fref.first - Xref * Fref.second, Y, 1., X, -Fref.second);
}

template <typename T>
inline double
PolImg<T>::_newton(const double x0, const double xL, const double xU, p_dUniv f,
                   const double TOL, const unsigned MAXIT, const double* rusr,
                   const int* iusr) const
{
  double xk                    = std::max(xL, std::min(xU, x0)), dk;
  std::pair<double, double> fk = f(xk, rusr, iusr);

  for (unsigned int it = 0; it < MAXIT; it++)
  {
    if (std::fabs(fk.first) < TOL) return xk;
    if (fk.second == 0) throw Exceptions(Exceptions::ROOT);
    dk = fk.first / fk.second;
    if (mc::isequal(xk, xL) && dk > 0) return xk;
    if (mc::isequal(xk, xU) && dk < 0) return xk;
    xk = std::max(xL, std::min(xU, xk - dk));
    fk = f(xk, rusr, iusr);
  }

  throw Exceptions(Exceptions::ROOT);
}

template <typename T>
inline double
PolImg<T>::_secant(const double x0, const double x1, const double xL,
                   const double xU, p_Univ f, const double TOL,
                   const unsigned MAXIT, const double* rusr,
                   const int* iusr) const
{
  double xkm = std::max(xL, std::min(xU, x0));
  double fkm = f(xkm, rusr, iusr);
  double xk  = std::max(xL, std::min(xU, x1));

  for (unsigned int it = 0; it < MAXIT; it++)
  {
    double fk = f(xk, rusr, iusr);
    if (std::fabs(fk) < TOL) return xk;
    double Bk = (fk - fkm) / (xk - xkm);
    if (Bk == 0) throw Exceptions(Exceptions::ROOT);
    if (isequal(xk, xL) && fk / Bk > 0) return xk;
    if (isequal(xk, xU) && fk / Bk < 0) return xk;
    xkm = xk;
    fkm = fk;
    xk  = std::max(xL, std::min(xU, xk - fk / Bk));
  }

  throw Exceptions(Exceptions::ROOT);
}

template <typename T>
inline double
PolImg<T>::_goldsect(const double xL, const double xU, p_Univ f,
                     const double TOL, const unsigned MAXIT, const double* rusr,
                     const int* iusr) const
{
  const double phi = 2. - (1. + std::sqrt(5.)) / 2.;
  const double fL = f(xL, rusr, iusr), fU = f(xU, rusr, iusr);
  if (fL * fU > 0) throw Exceptions(Exceptions::ROOT);
  const double xm = xU - phi * (xU - xL), fm = f(xm, rusr, iusr);
  return _goldsect_iter(true, xL, fL, xm, fm, xU, fU, f, TOL, MAXIT, rusr,
                        iusr);
}

template <typename T>
inline double
PolImg<T>::_goldsect_iter(const bool init, const double a, const double fa,
                          const double b, const double fb, const double c,
                          const double fc, p_Univ f, const double TOL,
                          const unsigned MAXIT, const double* rusr,
                          const int* iusr) const
// a and c are the current bounds; the minimum is between them.
// b is a center point
{
  static thread_local unsigned int iter;
  iter             = (init ? 1 : iter + 1);
  const double phi = 2. - (1. + std::sqrt(5.)) / 2.;
  bool b_then_x    = (c - b > b - a);
  double x         = (b_then_x ? b + phi * (c - b) : b - phi * (b - a));
  if (std::fabs(c - a) < TOL * (std::fabs(b) + std::fabs(x)) || iter > MAXIT)
    return (c + a) / 2.;
  double fx = f(x, rusr, iusr);
  if (b_then_x)
    return (fa * fx < 0 ? _goldsect_iter(false, a, fa, b, fb, x, fx, f, TOL,
                                         MAXIT, rusr, iusr)
                        : _goldsect_iter(false, b, fb, x, fx, c, fc, f, TOL,
                                         MAXIT, rusr, iusr));
  return (fa * fb < 0 ? _goldsect_iter(false, a, fa, x, fx, b, fb, f, TOL,
                                       MAXIT, rusr, iusr)
                      : _goldsect_iter(false, x, fx, b, fb, c, fc, f, TOL,
                                       MAXIT, rusr, iusr));
}

template <typename T>
inline void
PolImg<T>::add_semilinear_cuts(FFOp* pOp, PolVar<T> const& X, double const& XL,
                               double const& XU, PolVar<T> const& Y,
                               typename PolCut<T>::TYPE const sense, p_dUniv f,
                               double const* rpar, int const* ipar)
{
  // Subdivision of X at its breakpoints, with continuous, binary or SOS2
  // auxiliaries, and the cut of the interpolant of f at its knots
  int const type = (options.BREAKPOINT_TYPE == Options::CONT   ? 0
                    : options.BREAKPOINT_TYPE == Options::BIN  ? 1
                    : options.BREAKPOINT_TYPE == Options::SOS2 ? 2
                                                               : -1);
  if (type >= 0)
  {
    std::vector<double> const& XKNOT = X.create_subdiv(XL, XU);
    if (XKNOT.size() > 2)
    {
      switch (type)
      {
        case 0:
          X.CONT_subdiv(pOp);
          break;
        case 1:
          X.BIN_subdiv(pOp);
          break;
        case 2:
          X.SOS2_subdiv(pOp);
          break;
      }
      std::vector<double> YKNOT(XKNOT.size());
      for (size_t k = 0; k < XKNOT.size(); ++k)
        YKNOT[k] = f(XKNOT[k], rpar, ipar).first;
      add_subdivision_cut(pOp, X, Y, YKNOT.data(), sense, type);
      return;
    }
  }

  // Append secant cut
  add_secant_cut(pOp, X, XL, XU, Y, f(XL, rpar, ipar).first,
                 f(XU, rpar, ipar).first, sense);
}

template <typename T>
inline void
PolImg<T>::add_secant_cut(FFOp* pOp, PolVar<T> const& X, double const XL,
                          double const XU, PolVar<T> const& Y, double const YL,
                          double const YU, typename PolCut<T>::TYPE const sense)
{
  // dX·Y - dY·X <= dX·YL - dY·XL, without a division
  double dX = XU - XL, dY = YU - YL;

  // Both coefficients vanish with the range of X: multiplied by the power of
  // two that brings the larger one into [0.5,1), which changes no digit
  double const amax = std::max(std::fabs(dX), std::fabs(dY));
  if (amax > 0. && amax < 0.5)
  {
    int e;
    std::frexp(amax, &e);
    dX = std::ldexp(dX, -e);
    dY = std::ldexp(dY, -e);
  }

  // Right-hand side from the end point that leaves both on the feasible
  // side: the two agree but for the rounding of the products
  double const bL = dX * YL - dY * XL, bU = dX * YU - dY * XU;
  double const b = (sense == PolCut<T>::LE   ? std::max(bL, bU)
                    : sense == PolCut<T>::GE ? std::min(bL, bU)
                                             : bL);
  add_cut(pOp, sense, b, Y, dX, X, -dY);
}

template <typename T>
inline std::vector<double> const&
PolImg<T>::add_subdivision(FFOp* pOp, unsigned const Nk, PolVar<T> const& X,
                           double const* Xk, int const type)
{
  // Local save of any preexisting breakpoints, reset and redefine
  std::set<double> Xbkpts = X.breakpts();
  X.breakpts().clear();
  X.reset_subdiv();
  for (unsigned i = 1; i + 1 < Nk; ++i) X.add_breakpt(Xk[i]);
  X.create_subdiv(Xk[0], Xk[Nk - 1]);

  // Represent variable range using linear continuous, linear binary or SOS2
  // encoding
  switch (type)
  {
    default:
    case 0:
      X.CONT_subdiv(pOp);
      break;
    case 1:
      X.BIN_subdiv(pOp);
      break;
    case 2:
      X.SOS2_subdiv(pOp);
      break;
  }

  // Restore any preexisting breakpoints
  X.breakpts() = Xbkpts;
  return X.subdiv().first;
}

template <typename T>
inline void
PolImg<T>::add_subdivision_cut(FFOp* pOp, PolVar<T> const& X,
                               PolVar<T> const& Y, double const* Yk,
                               typename PolCut<T>::TYPE const sense,
                               int const type)
{
  auto const& [XKNOT, subvar] = X.subdiv();
  size_t const NK             = XKNOT.size();
  switch (type)
  {
    default:
    case 0:
    case 1:
      // Y = Yk[0] + sum_i (Yk[i+1]-Yk[i]) delta_i
      _coef.resize(NK - 1);
      for (size_t i = 0; i + 1 < NK; ++i) _coef[i] = Yk[i] - Yk[i + 1];
      add_cut(pOp, sense, Yk[0], _coef.size(), subvar.data(), _coef.data(), Y,
              1.);
      break;

    case 2:
      // Y = sum_i Yk[i] lambda_i
      _coef.resize(NK);
      for (size_t i = 0; i < NK; ++i) _coef[i] = -Yk[i];
      add_cut(pOp, sense, 0., _coef.size(), subvar.data(), _coef.data(), Y, 1.);
      break;
  }
}

template <typename T>
inline void
PolImg<T>::add_semilinear_cuts(FFOp* pOp, unsigned const Nk, PolVar<T> const& X,
                               double const* Xk, PolVar<T> const& Y,
                               double const* Yk,
                               typename PolCut<T>::TYPE const sense,
                               int const type)
{
  if (Nk < 2)
    return;

  else if (Nk == 2 || type < 0 || type > 2)
  {
    add_secant_cut(pOp, X, Xk[0], Xk[Nk - 1], Y, Yk[0], Yk[Nk - 1], sense);
    return;
  }

  // Subdivision at the breakpoints, then values at its knots, which are among
  // the breakpoints
  std::vector<double> const& XKNOT = add_subdivision(pOp, Nk, X, Xk, type);
  std::vector<double> YKNOT;
  YKNOT.reserve(XKNOT.size());
  for (unsigned k = 0; k < Nk && YKNOT.size() < XKNOT.size(); ++k)
    if (Xk[k] == XKNOT[YKNOT.size()]) YKNOT.push_back(Yk[k]);
  if (YKNOT.size() != XKNOT.size()) throw Exceptions(Exceptions::INTERNAL);
  add_subdivision_cut(pOp, X, Y, YKNOT.data(), sense, type);
}

#ifdef MC__POLIMG_PWMCCORMICK_1D
template <typename T>
inline bool
PolImg<T>::_pwmccormick_cuts(FFOp* pOp, const PolVar<T>& X1, const double X1L,
                             const double X1U, const PolVar<T>& X2,
                             const double X2L, const double X2U,
                             const PolVar<T>& Y)
{
  switch (options.BREAKPOINT_TYPE)
  {
    case Options::BIN:
    {
      const std::vector<double>& XKNOT = X1.create_subdiv(X1L, X1U);
      const unsigned NINTS             = XKNOT.size() - 1;
      if (NINTS > 1)
      {
        std::vector<double> coef(NINTS);
        std::vector<PolVar<T>> auxr(NINTS);
        for (unsigned k = 0; k < NINTS; k++)
        {
          coef[k] = XKNOT[k + 1] - XKNOT[k];
          auxr[k] = *_append_aux(Op<T>::zeroone() * (X2U - X2L), true);
        }
        // Represent variable subdivision using linear binary transformation
        const std::vector<PolVar<T>>& aux1 = X1.BIN_subdiv(pOp);
        // Cut (46) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        add_cut(pOp, PolCut<T>::EQ, X1L * X2L, NINTS, auxr.data(), coef.data(),
                X1, X2L, X2, X1L, Y, -1.);
        // Cuts (50) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        for (unsigned k = 0; k < NINTS; k++)
        {
          add_cut(pOp, PolCut<T>::GE, 0., aux1[k], X2U - X2L, auxr[k], -1.);
          add_cut(pOp, PolCut<T>::LE, X2U, aux1[k], X2U - X2L, auxr[k], -1., X2,
                  1.);
          if (k)
            add_cut(pOp, PolCut<T>::LE, 0., auxr[k], 1., auxr[k - 1], -1.);
          else
            add_cut(pOp, PolCut<T>::GE, X2L, X2, 1., auxr[0], -1.);
        }
      }
      break;
    }
    case Options::SOS2:
    default:
      break;
  }
  return true;
}
#else
template <typename T>
inline bool
PolImg<T>::_pwmccormick_cuts(FFOp* pOp, const PolVar<T>& X1, const double X1L,
                             const double X1U, const PolVar<T>& X2,
                             const double X2L, const double X2U,
                             const PolVar<T>& Y)
{
  switch (options.BREAKPOINT_TYPE)
  {
    case Options::BIN:
    {
      const std::vector<double>& X1KNOT = X1.create_subdiv(X1L, X1U);
      const unsigned NX1INTS            = X1KNOT.size() - 1;
      const std::vector<double>& X2KNOT = X2.create_subdiv(X2L, X2U);
      const unsigned NX2INTS            = X2KNOT.size() - 1;

      if (NX1INTS > 1 && NX2INTS == 1)
      {
        std::vector<double> coef(NX1INTS);
        std::vector<PolVar<T>> auxr(NX1INTS);
        for (unsigned k = 0; k < NX1INTS; k++)
        {
          coef[k] = X1KNOT[k + 1] - X1KNOT[k];
          auxr[k] = *_append_aux(Op<T>::zeroone() * (X2U - X2L), true);
        }
        // Represent variable subdivision using linear binary transformation
        const std::vector<PolVar<T>>& aux1 = X1.BIN_subdiv(pOp);
        // Cut (46) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        add_cut(pOp, PolCut<T>::EQ, X1L * X2L, NX1INTS, auxr.data(),
                coef.data(), X1, X2L, X2, X1L, Y, -1.);
        // Cuts (50) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        for (unsigned k = 0; k < NX1INTS; k++)
        {
          add_cut(pOp, PolCut<T>::GE, 0., aux1[k], X2U - X2L, auxr[k], -1.);
          add_cut(pOp, PolCut<T>::LE, X2U, aux1[k], X2U - X2L, auxr[k], -1., X2,
                  1.);
          if (k)
            add_cut(pOp, PolCut<T>::LE, 0., auxr[k], 1., auxr[k - 1], -1.);
          else
            add_cut(pOp, PolCut<T>::GE, X2L, X2, 1., auxr[0], -1.);
        }
        break;
      }

      else if (NX1INTS == 1 && NX2INTS > 1)
      {
        std::vector<double> coef(NX2INTS);
        std::vector<PolVar<T>> auxr(NX2INTS);
        for (unsigned k = 0; k < NX2INTS; k++)
        {
          coef[k] = X2KNOT[k + 1] - X2KNOT[k];
          auxr[k] = *_append_aux(Op<T>::zeroone() * (X1U - X1L), true);
        }
        // Represent variable subdivision using linear binary transformation
        const std::vector<PolVar<T>>& aux2 = X2.BIN_subdiv(pOp);
        // Cut (46) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        add_cut(pOp, PolCut<T>::EQ, X1L * X2L, NX2INTS, auxr.data(),
                coef.data(), X1, X2L, X2, X1L, Y, -1.);
        // Cuts (50) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        for (unsigned k = 0; k < NX2INTS; k++)
        {
          add_cut(pOp, PolCut<T>::GE, 0., aux2[k], X1U - X1L, auxr[k], -1.);
          add_cut(pOp, PolCut<T>::LE, X1U, aux2[k], X1U - X1L, auxr[k], -1., X1,
                  1.);
          if (k)
            add_cut(pOp, PolCut<T>::LE, 0., auxr[k], 1., auxr[k - 1], -1.);
          else
            add_cut(pOp, PolCut<T>::GE, X1L, X1, 1., auxr[0], -1.);
        }
        break;
      }

      else if (NX1INTS > 1 && NX2INTS > 1)
      {
        std::vector<double> coef(NX1INTS * NX2INTS);
        std::vector<PolVar<T>> auxr(NX1INTS * NX2INTS);
        for (unsigned i = 0, k = 0; i < NX1INTS; i++)
        {
          for (unsigned j = 0; j < NX2INTS; j++, k++)
          {
            coef[k] = (X1KNOT[i + 1] - X1KNOT[i]) * (X2KNOT[j + 1] - X2KNOT[j]);
            auxr[k] = *_append_aux(Op<T>::zeroone(), true);
          }
        }
        // Represent variable subdivision using linear binary transformation
        const std::vector<PolVar<T>>& aux1 = X1.BIN_subdiv(pOp);
        const std::vector<PolVar<T>>& aux2 = X2.BIN_subdiv(pOp);
        // Cut (46) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        add_cut(pOp, PolCut<T>::EQ, X1L * X2L, NX1INTS * NX2INTS, auxr.data(),
                coef.data(), X1, X2L, X2, X1L, Y, -1.);
        // Cuts (50) in Gounaris et al. (2009), DOI: 10.1021/ie8016048
        for (unsigned i = 0, k = 0; i < NX1INTS; i++)
        {
          for (unsigned j = 0; j < NX2INTS; j++, k++)
          {
            add_cut(pOp, PolCut<T>::LE, 1., aux1[i], 1., aux2[j], 1., auxr[k],
                    -1.);
            if (j)
              add_cut(pOp, PolCut<T>::LE, 0., auxr[k], 1., auxr[k - 1], -1.);
            else
              add_cut(pOp, PolCut<T>::GE, 0., aux1[i], 1., auxr[i * NX2INTS],
                      -1.);
            if (i)
              add_cut(pOp, PolCut<T>::LE, 0., auxr[k], 1., auxr[k - NX2INTS],
                      -1.);
            else
              add_cut(pOp, PolCut<T>::GE, 0., aux2[j], 1., auxr[j], -1.);
          }
        }
        break;
      }

      return false;
    }

    case Options::SOS2:
    default:
      return false;
  }

  return true;
}
#endif
template <typename T>
inline PolVar<T>
inv(const PolVar<T>& Var1)
{
  return pow(Var1, -1);
}

template <typename T>
inline PolVar<T>
sqr(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::sqr(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_SQR(const PolVar<T>* VarR, FFVar* pVar1, FFOp* pOp)
{
  assert(VarR && pVar1);
  if (pVar1->cst())
    add_cut(pOp, PolCut<T>::EQ, mc::sqr(pVar1->num().val()), *VarR, 1.);

  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    assert(itVar1 != _Vars.end());
    _add_cuts_SQR(VarR, itVar1->second, pOp);
  }
}

template <typename T>
inline void
PolImg<T>::_add_cuts_SQR(const PolVar<T>* VarR, const PolVar<T>* Var1,
                         FFOp* pOp)
{
  assert(VarR && Var1);
  if (pOp && options.ALLOW_NLIN.count(FFOp::SQR))
  {
    add_cut(pOp, *VarR, *Var1);
  }

  else if (options.ALLOW_QUAD)
  {
    auto itCut = add_cut(pOp, PolCut<T>::EQ, 0., *VarR, -1.);
    (*itCut)->append(*Var1, *Var1, 1.);
  }

  else
  {
    struct loc
    {
      static std::pair<double, double>
      sqr(const double x, const double* rusr, const int* iusr)
      {
        return std::make_pair(x * x, 2. * x);
      }
    };
    add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                        Op<T>::u(Var1->_range), *VarR, PolCut<T>::LE, loc::sqr);
    add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                      Op<T>::u(Var1->_range), *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::GE, loc::sqr);
  }
}

template <typename T>
inline void
PolImg<T>::_add_cuts_SQR(const PolVar<T>* VarR, FFVar* pVar1)
{
  return _add_cuts_SQR(VarR, pVar1, VarR->_var->opdef().first);
}

template <typename T>
inline void
PolImg<T>::append_cuts_SQR(PolVar<T> const& VarR, PolVar<T> const& Var1,
                           FFOp* pOp)
{
  double cst1            = 0.;
  PolVar<T> const* pVar1 = _find_operand(Var1, cst1);

  if (!pVar1)
    add_cut(pOp, PolCut<T>::EQ, mc::sqr(cst1), VarR, 1.);
  else
    _add_cuts_SQR(&VarR, pVar1, pOp);
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_SQR(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1)
{
  if (!pVar1->cst() && !options.ALLOW_NLIN.count(FFOp::SQR) &&
      !options.ALLOW_QUAD)
    return false;
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst())
    pLQ->substitute(VarR, sqr(pVar1->num().val()));
  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    pLQ->substitute(VarR, 1., itVar1->second, itVar1->second);
  }
  return true;
}

template <typename T>
inline PolVar<T>
sqrt(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::sqrt(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_SQRT(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::sqrt(pVar1->num().val()), *VarR, 1.);
    return;
  }

  else if (options.ALLOW_NLIN.count(FFOp::SQRT))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
  }

  else
  {
    auto itVar1 = _Vars.find(pVar1->id());
    struct loc
    {
      static std::pair<double, double>
      sqr(const double x, const double* rusr, const int* iusr)
      {
        return std::make_pair(x * x, 2. * x);
      }
      static std::pair<double, double>
      sqrt(const double x, const double* rusr, const int* iusr)
      {
        return std::make_pair(std::sqrt(x), 1 / (2 * std::sqrt(x)));
      }
    };
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::sqrt);
    add_sandwich_cuts(VarR->_var->opdef().first, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), PolCut<T>::GE,
                      loc::sqr);
  }
}

template <typename T>
inline PolVar<T>
pow(const PolVar<T>& Var1, const double dExp)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::pow(Var1._range, dExp), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_DPOW(const PolVar<T>* VarR, FFVar* pVar1,
                          const double dExp)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::pow(pVar1->num().val(), dExp), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::DPOW))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  struct loc
  {
    static std::pair<double, double>
    dpow(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::pow(x, *rusr), *rusr * std::pow(x, *rusr - 1));
    }
  };
  auto itVar1 = _Vars.find(pVar1->id());

  // Convex case
  if (dExp >= 1 || dExp <= 0)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::dpow, &dExp);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::dpow, &dExp);
  }

  // Concave case
  else
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::dpow, &dExp);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::dpow, &dExp);
  }
}

template <typename T>
inline PolVar<T>
pow(const PolVar<T>& Var1, const int iExp)
{
#ifdef MC__POLIMG_CHECK
  if (iExp == 0 || iExp == 1 || iExp == 2)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
#endif
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::pow(Var1._range, iExp), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_IPOW(const PolVar<T>* VarR, FFVar* pVar1, const int iExp)
{
  assert(iExp > 2 || iExp < 0);
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::pow(pVar1->num().val(), iExp), *VarR, 1.);
    return;
  }

  // No linearization
  if (options.ALLOW_NLIN.count(FFOp::IPOW))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  _add_cuts_IPOW(VarR, itVar1->second, iExp, VarR->_var->opdef().first);
}

template <typename T>
inline void
PolImg<T>::append_cuts_IPOW(PolVar<T> const& VarR, PolVar<T> const& Var1,
                            int const iExp, FFOp* pOp)
{
  double cst1            = 0.;
  PolVar<T> const* pVar1 = _find_operand(Var1, cst1);

  if (!pVar1)
    add_cut(pOp, PolCut<T>::EQ, std::pow(cst1, iExp), VarR, 1.);
  else if (iExp == 0)
    add_cut(pOp, PolCut<T>::EQ, 1., VarR, 1.);
  else if (iExp == 1)
    add_cut(pOp, PolCut<T>::EQ, 0., VarR, 1., *pVar1, -1.);
  else if (iExp == 2)
    _add_cuts_SQR(&VarR, pVar1, nullptr);
  else
    _add_cuts_IPOW(&VarR, pVar1, iExp, pOp);
}

template <typename T>
inline void
PolImg<T>::_add_cuts_IPOW(const PolVar<T>* VarR, const PolVar<T>* Var1,
                          const int iExp, FFOp* pOp)
{
  assert(VarR && Var1 && (iExp > 2 || iExp < 0));
  struct loc
  {
    static std::pair<double, double>
    pow(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::pow(x, *iusr), *iusr * std::pow(x, *iusr - 1));
    }
    static std::pair<double, double>
    powcvu(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::pow(x, *iusr), *iusr * std::pow(x, *iusr - 1));
    }
  };
  // Positive even exponent term
  if (iExp > 0 && !(iExp % 2))
  {
    add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                        Op<T>::u(Var1->_range), *VarR, PolCut<T>::LE, loc::pow,
                        0, &iExp);
    add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                      Op<T>::u(Var1->_range), *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::GE, loc::pow, 0,
                      &iExp);
  }

  // Positive odd exponent term
  else if (iExp > 0 && options.ROOT_USE)
  {
    // -- Convex Portion
    if (Op<T>::l(Var1->_range) >= 0.)
    {
      add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                          Op<T>::u(Var1->_range), *VarR, PolCut<T>::LE,
                          loc::pow, 0, &iExp);
      add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                        Op<T>::u(Var1->_range), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::GE, loc::pow, 0,
                        &iExp);
    }
    // -- Concave Portion
    else if (Op<T>::u(Var1->_range) <= 0.)
    {
      add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                          Op<T>::u(Var1->_range), *VarR, PolCut<T>::GE,
                          loc::pow, 0, &iExp);
      add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                        Op<T>::u(Var1->_range), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::LE, loc::pow, 0,
                        &iExp);
    }
    // -- Nonconvex/Nonconcave Portion
    else
    {
      switch (options.BREAKPOINT_TYPE)
      {
        case PolImg<T>::Options::CONT:
        case PolImg<T>::Options::BIN:
        case PolImg<T>::Options::SOS2:
        {
          const unsigned NKNOTS = Var1->create_subdiv(Op<T>::l(Var1->_range),
                                                      Op<T>::u(Var1->_range))
                                      .size();
          if (NKNOTS > 2)
          {
            struct dc
            {
              static std::pair<double, double>
              pow1(const double x, const double* rusr, const int* iusr)
              {
                return std::make_pair(
                    x < 0 ? std::pow(x, *iusr) : 0.,
                    x < 0 ? *iusr * std::pow(x, *iusr - 1) : 0.);
              }
              static std::pair<double, double>
              pow2(const double x, const double* rusr, const int* iusr)
              {
                return std::make_pair(
                    x > 0 ? std::pow(x, *iusr) : 0.,
                    x > 0 ? *iusr * std::pow(x, *iusr - 1) : 0.);
              }
            };
            PolVar<T>* Var3 = _append_aux(Op<T>::pow(Var1->_range, iExp), true);
            PolVar<T>* Var4 = _append_aux(Op<T>::pow(Var1->_range, iExp), true);
            add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                                Op<T>::u(Var1->_range), *Var3, PolCut<T>::GE,
                                dc::pow1, 0, &iExp);
            add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                              Op<T>::u(Var1->_range), *Var3,
                              Op<T>::l(VarR->_range), 0., PolCut<T>::LE,
                              dc::pow1, 0, &iExp);
            add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                                Op<T>::u(Var1->_range), *Var4, PolCut<T>::LE,
                                dc::pow2, 0, &iExp);
            add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                              Op<T>::u(Var1->_range), *Var4, 0.,
                              Op<T>::u(VarR->_range), PolCut<T>::GE, dc::pow2,
                              0, &iExp);
            add_cut(pOp, PolCut<T>::EQ, 0., *VarR, 1., *Var3, -1., *Var4, -1.);
            break;
          }
          // No break in order to append other "normal" cuts if no breakpoints
        }
        case PolImg<T>::Options::NONE:
        default:
        {
          struct fct
          {
            static std::pair<double, double>
            powoddfunc(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(((*iusr - 1) * x - (*iusr) * (*rusr)) *
                                            std::pow(x, *iusr - 1) +
                                        std::pow(*rusr, *iusr),
                                    (*iusr) * (*iusr - 1) * (x - (*rusr)) *
                                        std::pow(x, *iusr - 2));
            }
          };
          double xJcc = Op<T>::u(Var1->_range);
          xJcc = _newton(Op<T>::l(Var1->_range), Op<T>::l(Var1->_range), 0.,
                         fct::powoddfunc, options.ROOT_TOL, options.ROOT_MAXIT,
                         &xJcc, &iExp);
          if (mc::isequal(xJcc, Op<T>::l(Var1->_range)))
            add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                                Op<T>::u(Var1->_range), *VarR, PolCut<T>::LE,
                                loc::pow, 0, &iExp);
          else
            add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range), xJcc, *VarR,
                              Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                              PolCut<T>::LE, loc::pow, 0, &iExp);

          double xJcv = Op<T>::l(Var1->_range);
          xJcv = _newton(Op<T>::u(Var1->_range), 0., Op<T>::u(Var1->_range),
                         fct::powoddfunc, options.ROOT_TOL, options.ROOT_MAXIT,
                         &xJcv, &iExp);
          if (mc::isequal(xJcv, Op<T>::u(Var1->_range)))
            add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                                Op<T>::u(Var1->_range), *VarR, PolCut<T>::GE,
                                loc::pow, 0, &iExp);
          else
            add_sandwich_cuts(pOp, *Var1, xJcv, Op<T>::u(Var1->_range), *VarR,
                              Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                              PolCut<T>::GE, loc::pow, 0, &iExp);
          break;
        }
      }
    }
  }

  // Negative exponent term
  else if (iExp < 0)
  {
    // -- Unbounded Case: zero in the range, no cut (as for a quotient)
    if (_has_zero(Var1->_range)) return;
    // -- Convex Case
    if (!(iExp % 2) || Op<T>::l(Var1->_range) > 0.)
    {
      add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                          Op<T>::u(Var1->_range), *VarR, PolCut<T>::LE,
                          loc::pow, 0, &iExp);
      add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                        Op<T>::u(Var1->_range), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::GE, loc::pow, 0,
                        &iExp);
    }
    // -- Concave Case
    else
    {
      add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                          Op<T>::u(Var1->_range), *VarR, PolCut<T>::GE,
                          loc::pow, 0, &iExp);
      add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                        Op<T>::u(Var1->_range), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::LE, loc::pow, 0,
                        &iExp);
    }
  }
}

template <typename T>
inline PolVar<T>
cheb(const PolVar<T>& Var1, const unsigned iOrd)
{
#ifdef MC__POLIMG_CHECK
  if (iOrd <= 2)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
#endif
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
#ifdef MC__POLIMG_DEBUG_CHEB
  std::cout << "X = " << Var1._range << std::endl;
  std::cout << "Cheb(" << Var1._range << "," << iOrd
            << ") = " << Op<T>::cheb(Var1._range, iOrd) << std::endl;
#endif
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::cheb(Var1._range, iOrd), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_CHEB(const PolVar<T>* VarR, FFVar* pVar1,
                          const unsigned iOrd)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            mc::cheb(pVar1->num().val(), iOrd), *VarR, 1.);
    return;
  }

  // No relaxation
  if (options.ALLOW_NLIN.count(FFOp::CHEB))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  _add_cuts_CHEB(VarR, itVar1->second, iOrd, VarR->_var->opdef().first);
}

template <typename T>
inline void
PolImg<T>::append_cuts_CHEB(PolVar<T> const& VarR, PolVar<T> const& Var1,
                            unsigned const iOrd, FFOp* pOp)
{
  double cst1            = 0.;
  PolVar<T> const* pVar1 = _find_operand(Var1, cst1);

  if (!pVar1)
    add_cut(pOp, PolCut<T>::EQ, mc::cheb(cst1, iOrd), VarR, 1.);
  else if (iOrd == 0)
    add_cut(pOp, PolCut<T>::EQ, 1., VarR, 1.);
  else if (iOrd == 1)
    add_cut(pOp, PolCut<T>::EQ, 0., VarR, 1., *pVar1, -1.);
  else
    _add_cuts_CHEB(&VarR, pVar1, iOrd, pOp);
}

template <typename T>
inline void
PolImg<T>::_add_cuts_CHEB(const PolVar<T>* VarR, const PolVar<T>* Var1,
                          const unsigned iOrd, FFOp* pOp)
{
  assert(VarR && Var1);
  // The cuts are those of the polynomial over [-1,1]: over a part of that
  // range, the secant between its ends does not bound the polynomial
  if (Op<T>::l(Var1->_range) != -1. || Op<T>::u(Var1->_range) != 1.)
    throw Exceptions(Exceptions::CHEB);

  struct loc
  {
    static std::pair<double, double>
    cheb(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(mc::cheb(x, *iusr),
                            *iusr * mc::cheb2(x, *iusr - 1));
    }
  };
  const int iusr = iOrd;

  // Positive even order
  if (iOrd > 0 && !(iOrd % 2))
  {
    add_semilinear_cuts(pOp, *Var1, Op<T>::l(Var1->_range),
                        Op<T>::u(Var1->_range), *VarR, PolCut<T>::LE, loc::cheb,
                        0, &iusr);
    double xJL = std::cos(mc::PI * (1. + 1. / (double)iOrd));
    add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range), xJL, *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::cheb, 0, &iusr);
    double xJU = std::cos(mc::PI / (double)iOrd);
    add_sandwich_cuts(pOp, *Var1, xJU, Op<T>::u(Var1->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::cheb, 0, &iusr);
  }

  // Positive odd order
  else
  {
    double xJL = std::cos(mc::PI * (1. + 1. / (double)iOrd));
    add_sandwich_cuts(pOp, *Var1, Op<T>::l(Var1->_range), xJL, *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::cheb, 0, &iusr);
    double xJU = std::cos(mc::PI / (double)iOrd);
    add_sandwich_cuts(pOp, *Var1, xJU, Op<T>::u(Var1->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::cheb, 0, &iusr);
  }
}

template <typename T>
inline PolVar<T>
prod(const unsigned nVar, const PolVar<T>* pVar)
{
#ifdef MC__POLIMG_CHECK
  if (nVar <= 2)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
#endif
  FFBase* dag = pVar->_var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  std::vector<T> IVar;
  IVar.reserve(nVar);
  for (unsigned i = 0; i < nVar; i++) IVar.push_back(pVar[i]._range);
  PolVar<T>* pVarR = pVar->_img->_append_var(
      pFFVarR, Op<T>::prod(IVar.size(), IVar.data()), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_PROD(PolVar<T> const* VarR,
                          std::vector<FFVar*> const& vVar)
{
  // No linearization
  if (options.ALLOW_NLIN.count(FFOp::PROD))
  {
    auto itCut = add_cut(VarR->_var->opdef().first, *VarR);
    for (unsigned i = 0; i < vVar.size(); ++i)
    {
      auto itVari = _Vars.find(vVar[i]->id());
      (*itCut)->append(*itVari->second);
    }
    return;
  }

  std::vector<PolVar<T>> vPolVar;
  double scalR = 1.;
  bool isCen   = true;
  auto it      = vVar.begin();
  for (unsigned i = 0; it != vVar.end(); ++it, i++)
  {
    // Detect constant operands
    if ((*it)->cst())
    {
      scalR *= (*it)->num().val();
      continue;
    }
    // Look for corresponding variable in polyhedral image
    auto itVar = _Vars.find((*it)->id());
    assert(itVar->second);
    if (isequal(Op<T>::diam(itVar->second->_range), 0.))
    {
      scalR *= Op<T>::mid(itVar->second->_range);
      continue;
    }
    vPolVar.push_back(*(itVar->second));
    if (!isequal(Op<T>::mid(itVar->second->_range), 0.)) isCen = false;
  }
#ifdef MC__POLIMG_DEBUG_PROD
  std::cout << "CENTERED:" << (isCen ? "Y" : "N") << std::endl;
#endif

  _add_cuts_PROD(VarR, vPolVar, scalR, isCen, VarR->_var->opdef().first);
}

template <typename T>
inline void
PolImg<T>::append_cuts_PROD(PolVar<T> const& VarR,
                            std::vector<PolVar<T>> const& vVar, FFOp* pOp)
{
  std::vector<PolVar<T>> vPolVar;
  double scalR = 1.;
  bool isCen   = true;
  for (auto const& Var : vVar)
  {
    // Detect constant operands
    double cst            = 0.;
    PolVar<T> const* pVar = _find_operand(Var, cst);
    if (!pVar)
    {
      scalR *= cst;
      continue;
    }
    if (isequal(Op<T>::diam(pVar->_range), 0.))
    {
      scalR *= Op<T>::mid(pVar->_range);
      continue;
    }
    vPolVar.push_back(*pVar);
    if (!isequal(Op<T>::mid(pVar->_range), 0.)) isCen = false;
  }

  _add_cuts_PROD(&VarR, vPolVar, scalR, isCen, pOp);
}

// Envelopes of the multilinear term z = scal * x_1 * ... * x_m over a box
// centred at zero, x_i in [-r_i,r_i]. With t_i = x_i/r_i and w =
// z/(scal*r_1*...*r_m), the hull of w = t_1*...*t_m over [-1,1]^m has one
// facet per sign vector s in {-1,1}^m,
//   sigma * w >= sum_i s_i * t_i - (m-1),  sigma = s_1*...*s_m,
// tight at the vertices that differ from s in at most one entry. With c_i =
// 1/r_i for i in a subset S and -1/r_i otherwise:
//   sum_i c_i x_i + w <= m-1   where m-|S| is odd  (upper bounds on w)
//   sum_i c_i x_i + w >= 1-m   where |S| is even   (lower bounds on w)
template <typename T>
inline void
PolImg<T>::_add_cuts_PROD(PolVar<T> const* VarR,
                          std::vector<PolVar<T>> const& vPolVar,
                          double const scalR, bool const isCen, FFOp const* pOp)
{
  // Case: Zero scaling factor in multilinear term
  if (isequal(scalR, 0.))
  {
    add_cut(pOp, PolCut<T>::EQ, 0., *VarR, 1.);
    return;
  }

  // Case: No operand left
  size_t const nVar = vPolVar.size();
  if (!nVar)
  {
    add_cut(pOp, PolCut<T>::EQ, scalR, *VarR, 1.);
    return;
  }

  // Case: Non-centered multilinear term -- a chain of binary products in
  // the order of the operands, with an auxiliary variable for each partial
  // product: the envelopes below are those of a box centred at zero
  if (!isCen)
  {
    FFOp* const pOpTimes = const_cast<FFOp*>(pOp);
    PolVar<T> part       = vPolVar[0];
    for (size_t i = 1; i < nVar; ++i)
    {
      if (i + 1 == nVar && isequal(scalR, 1.))
      {
        _add_cuts_TIMES(VarR, &part, &vPolVar[i], pOpTimes);
        return;
      }
      PolVar<T> next(this, part._range * vPolVar[i]._range, true);
      _add_cuts_TIMES(&next, &part, &vPolVar[i], pOpTimes);
      part = next;
    }
    add_cut(pOp, PolCut<T>::EQ, 0., *VarR, 1., part, -scalR);
    return;
  }

  // Case: Centered multilinear term
  double radR = 1.;
  for (auto const& PolVari : vPolVar) radR *= Op<T>::u(PolVari._range);
  double const coefR = 1. / (scalR * radR);

  // Subsets by increasing size, those of a size in lexicographic order
  std::vector<double> cPolVar(nVar);
  for (size_t nCut = 0; nCut <= nVar; ++nCut)
  {
    bool const upper = (nVar - nCut) % 2, lower = !(nCut % 2);
    if (!upper && !lower) continue;
    std::vector<size_t> ndxCut(nCut);
    for (size_t k = 0; k < nCut; ++k) ndxCut[k] = k;
    for (;;)
    {
#ifdef MC__POLIMG_DEBUG_PROD
      std::cout << "{";
      for (auto&& idx : ndxCut) std::cout << " " << idx;
      std::cout << " }\n";
#endif
      for (size_t i = 0, k = 0; i < nVar; i++)
      {
        if (k < nCut && ndxCut[k] == i)
        {
          cPolVar[i] = 1. / Op<T>::u(vPolVar[i]._range);
          k++;
        }
        else
          cPolVar[i] = -1. / Op<T>::u(vPolVar[i]._range);
      }
      if (upper)
        add_cut(pOp, PolCut<T>::LE, nVar - 1., nVar, vPolVar.data(),
                cPolVar.data(), *VarR, coefR);
      if (lower)
        add_cut(pOp, PolCut<T>::GE, 1. - nVar, nVar, vPolVar.data(),
                cPolVar.data(), *VarR, coefR);

      // Next subset of this size
      size_t k = nCut;
      while (k > 0 && ndxCut[k - 1] == nVar - nCut + k - 1) --k;
      if (!k) break;
      ++ndxCut[k - 1];
      for (; k < nCut; ++k) ndxCut[k] = ndxCut[k - 1] + 1;
    }
  }
}

template <typename T>
inline PolVar<T>
exp(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::exp(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_EXP(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::exp(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::EXP))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    exp(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::exp(x), std::exp(x));
    }
  };
  add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                      loc::exp);
  add_sandwich_cuts(
      VarR->_var->opdef().first, *itVar1->second,
      Op<T>::l(itVar1->second->_range), Op<T>::u(itVar1->second->_range), *VarR,
      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range), PolCut<T>::GE, loc::exp);
}

template <typename T>
inline PolVar<T>
log(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::log(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_LOG(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::log(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::LOG))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    exp(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::exp(x), std::exp(x));
    }
    static std::pair<double, double>
    log(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::log(x), 1 / x);
    }
  };
  add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                      loc::log);
  add_sandwich_cuts(VarR->_var->opdef().first, *VarR, Op<T>::l(VarR->_range),
                    Op<T>::u(VarR->_range), *itVar1->second,
                    Op<T>::l(itVar1->second->_range),
                    Op<T>::u(itVar1->second->_range), PolCut<T>::GE, loc::exp);
}

template <typename T>
inline PolVar<T>
xlog(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::xlog(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_XLOG(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            mc::xlog(pVar1->num().val()), *VarR, 1.);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    xlog(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(mc::xlog(x), std::log(x) + 1.);
    }
  };
  add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                      loc::xlog);
  add_sandwich_cuts(
      VarR->_var->opdef().first, *itVar1->second,
      Op<T>::l(itVar1->second->_range), Op<T>::u(itVar1->second->_range), *VarR,
      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range), PolCut<T>::GE, loc::xlog);
}

template <typename T>
inline PolVar<T>
cos(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::cos(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_COS(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::cos(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::COS))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    cos(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::cos(x), -std::sin(x));
    }
  };
  struct fct
  {
    static std::pair<double, double>
    cosfunc(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(
          (x - *rusr) * std::sin(x) + std::cos(x) - std::cos(*rusr),
          (x - *rusr) * std::cos(x));
    }
  };

  // Convex relaxation
  T IVar1 = itVar1->second->_range;
  int kL  = std::ceil(
      -0.5 * (1. + Op<T>::l(IVar1) / PI));  // offset for xL to be in [-pi,pi]
  double dxL = 2. * PI * kL;
  double xL1 = Op<T>::l(IVar1) + dxL, xU1 = Op<T>::u(IVar1) + dxL;
  assert(xL1 >= -PI && xL1 <= PI);

  if (xU1 >= PI)
  {
    const int kU     = std::ceil(-0.5 * (1. + Op<T>::u(IVar1) / PI));
    const double dxU = 2. * PI * kU;
    const double xU2 = Op<T>::u(IVar1) + dxU;
    assert(xU2 >= -PI && xU2 <= PI);

    double xJcv1 = Op<T>::l(IVar1);
    if (xL1 <= PI / 2.)
      xJcv1 = _newton(PI - dxL, Op<T>::l(IVar1), PI - dxL, fct::cosfunc,
                      options.ROOT_TOL, options.ROOT_MAXIT, &xJcv1, 0);
    double xJcv2 = Op<T>::u(IVar1);
    if (xU2 >= -PI / 2.)
      xJcv2 = _newton(-PI - dxU, -PI - dxU, Op<T>::u(IVar1), fct::cosfunc,
                      options.ROOT_TOL, options.ROOT_MAXIT, &xJcv2, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcv1,
                      PI - dxL, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::GE, loc::cos);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, -PI - dxU,
                      xJcv2, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::GE, loc::cos);
  }

  else if (xL1 >= PI / 2.)
  {
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::cos);
  }

  else if (xL1 >= -PI / 2. && xU1 <= PI / 2.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR, PolCut<T>::GE,
                        loc::cos);
  }

  else if (xL1 >= -PI / 2.)
  {
    double xJcv1 = Op<T>::l(IVar1);
    xJcv1 =
        _newton(Op<T>::u(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::cosfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcv1, 0);
    if (mc::isequal(xJcv1, Op<T>::u(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::cos(Xk[0], nullptr, nullptr).first,
                            loc::cos(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::GE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcv1,
                        Op<T>::u(IVar1), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::GE, loc::cos);
    }
  }

  else
  {
    double xJcv1 = Op<T>::u(IVar1);
    xJcv1 =
        _newton(Op<T>::l(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::cosfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcv1, 0);
    if (mc::isequal(xJcv1, Op<T>::l(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::cos(Xk[0], nullptr, nullptr).first,
                            loc::cos(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::GE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), xJcv1, *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::GE, loc::cos);
    }
  }

  // Concave relaxation
  kL  = std::ceil(-0.5 * (2. + Op<T>::l(IVar1) / PI));
  dxL = 2. * PI * kL;
  xL1 = Op<T>::l(IVar1) + dxL, xU1 = Op<T>::u(IVar1) + dxL;
  assert(xL1 >= -2. * PI && xL1 <= 0.);

  if (xU1 >= 0.)
  {
    const int kU     = std::ceil(-0.5 * (2. + Op<T>::u(IVar1) / PI));
    const double dxU = 2. * PI * kU;
    const double xU2 = Op<T>::u(IVar1) + dxU;
    assert(xU2 >= -2. * PI && xU2 <= 0.);

    double xJcc1 = Op<T>::l(IVar1);
    if (xL1 <= -PI / 2.)
      xJcc1 = _newton(-dxL, Op<T>::l(IVar1), -dxL, fct::cosfunc,
                      options.ROOT_TOL, options.ROOT_MAXIT, &xJcc1, 0);
    double xJcc2 = Op<T>::u(IVar1);
    if (xU2 >= -3. * PI / 2.)
      xJcc2 =
          _newton(-2. * PI - dxU, -2. * PI - dxU, Op<T>::u(IVar1), fct::cosfunc,
                  options.ROOT_TOL, options.ROOT_MAXIT, &xJcc2, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc1, -dxL,
                      *VarR, Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::cos);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      -2. * PI - dxU, xJcc2, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::LE, loc::cos);
  }

  else if (xL1 >= -PI / 2.)
  {
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::cos);
  }

  else if (xL1 >= -3. * PI / 2. && xU1 <= -PI / 2.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR, PolCut<T>::LE,
                        loc::cos);
  }

  else if (xL1 >= -3. * PI / 2.)
  {
    double xJcc1 = Op<T>::l(IVar1);
    xJcc1 =
        _newton(Op<T>::u(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::cosfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcc1, 0);
    if (mc::isequal(xJcc1, Op<T>::u(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::cos(Xk[0], nullptr, nullptr).first,
                            loc::cos(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::LE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc1,
                        Op<T>::u(IVar1), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::LE, loc::cos);
    }
  }

  else
  {
    double xJcc1 = Op<T>::u(IVar1);
    xJcc1 =
        _newton(Op<T>::l(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::cosfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcc1, 0);
    if (mc::isequal(xJcc1, Op<T>::l(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::cos(Xk[0], nullptr, nullptr).first,
                            loc::cos(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::LE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), xJcc1, *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::LE, loc::cos);
    }
  }
}

template <typename T>
inline PolVar<T>
sin(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::sin(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_SIN(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::sin(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::SIN))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    sin(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::sin(x), std::cos(x));
    }
  };
  struct fct
  {
    static std::pair<double, double>
    sinfunc(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(
          (*rusr - x) * std::cos(x) + std::sin(x) - std::sin(*rusr),
          (x - *rusr) * std::sin(x));
    }
  };

  // Convex relaxation
  T IVar1 = itVar1->second->_range;
  int kL =
      std::ceil(-0.5 * (0.5 + Op<T>::l(IVar1) /
                                  PI));  // offset for xL to be in [-pi/2,3pi/2]
  double dxL = 2. * PI * kL;
  double xL1 = Op<T>::l(IVar1) + dxL, xU1 = Op<T>::u(IVar1) + dxL;
  assert(xL1 >= -PI / 2. && xL1 <= 3. * PI / 2.);

  if (xU1 >= 3. * PI / 2.)
  {
    const int kU     = std::ceil(-0.5 * (0.5 + Op<T>::u(IVar1) / PI));
    const double dxU = 2. * PI * kU;
    const double xU2 = Op<T>::u(IVar1) + dxU;
    assert(xU2 >= -PI / 2. && xU2 <= 3. * PI / 2.);

    double xJcv1 = Op<T>::l(IVar1);
    if (xL1 <= PI)
      xJcv1 = _newton(3. * PI / 2. - dxL, Op<T>::l(IVar1), 3. * PI / 2. - dxL,
                      fct::sinfunc, options.ROOT_TOL, options.ROOT_MAXIT,
                      &xJcv1, 0);
    double xJcv2 = Op<T>::u(IVar1);
    if (xU2 >= 0.)
      xJcv2 =
          _newton(-PI / 2. - dxU, -PI / 2. - dxU, Op<T>::u(IVar1), fct::sinfunc,
                  options.ROOT_TOL, options.ROOT_MAXIT, &xJcv2, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcv1,
                      3. * PI / 2. - dxL, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::GE, loc::sin);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      -PI / 2. - dxU, xJcv2, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::GE, loc::sin);
  }

  else if (xL1 >= PI)
  {
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::sin);
  }

  else if (xL1 >= 0. && xU1 <= PI)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR, PolCut<T>::GE,
                        loc::sin);
  }

  else if (xL1 >= 0.)
  {
    double xJcv1 = Op<T>::l(IVar1);
    xJcv1 =
        _newton(Op<T>::u(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::sinfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcv1, 0);
    if (mc::isequal(xJcv1, Op<T>::u(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::sin(Xk[0], nullptr, nullptr).first,
                            loc::sin(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::GE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcv1,
                        Op<T>::u(IVar1), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::GE, loc::sin);
    }
  }

  else
  {
    double xJcv1 = Op<T>::u(IVar1);
    xJcv1 =
        _newton(Op<T>::l(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::sinfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcv1, 0);
    if (mc::isequal(xJcv1, Op<T>::l(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::sin(Xk[0], nullptr, nullptr).first,
                            loc::sin(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::GE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), xJcv1, *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::GE, loc::sin);
    }
  }

  // Concave relaxation
  kL  = std::ceil(-0.5 * (1.5 + Op<T>::l(IVar1) / PI));
  dxL = 2. * PI * kL;
  xL1 = Op<T>::l(IVar1) + dxL, xU1 = Op<T>::u(IVar1) + dxL;
  assert(xL1 >= -3. * PI / 2. && xL1 <= PI / 2.);

  if (xU1 >= PI / 2.)
  {
    const int kU     = std::ceil(-0.5 * (1.5 + Op<T>::u(IVar1) / PI));
    const double dxU = 2. * PI * kU;
    const double xU2 = Op<T>::u(IVar1) + dxU;
    assert(xU2 >= -3. * PI / 2. && xU2 <= PI / 2.);

    double xJcc1 = Op<T>::l(IVar1);
    if (xL1 <= 0.)
      xJcc1 =
          _newton(PI / 2. - dxL, Op<T>::l(IVar1), PI / 2. - dxL, fct::sinfunc,
                  options.ROOT_TOL, options.ROOT_MAXIT, &xJcc1, 0);
    double xJcc2 = Op<T>::u(IVar1);
    if (xU2 >= -PI)
      xJcc2 = _newton(-3. * PI / 2. - dxU, -3. * PI / 2. - dxU, Op<T>::u(IVar1),
                      fct::sinfunc, options.ROOT_TOL, options.ROOT_MAXIT,
                      &xJcc2, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc1,
                      PI / 2. - dxL, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::LE, loc::sin);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      -3. * PI / 2. - dxU, xJcc2, *VarR, Op<T>::l(VarR->_range),
                      Op<T>::u(VarR->_range), PolCut<T>::LE, loc::sin);
  }

  else if (xL1 >= 0.)
  {
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::sin);
  }

  else if (xL1 >= -PI && xU1 <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), Op<T>::u(IVar1), *VarR, PolCut<T>::LE,
                        loc::sin);
  }

  else if (xL1 >= -PI)
  {
    double xJcc1 = Op<T>::l(IVar1);
    xJcc1 =
        _newton(Op<T>::u(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::sinfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcc1, 0);
    if (mc::isequal(xJcc1, Op<T>::u(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::sin(Xk[0], nullptr, nullptr).first,
                            loc::sin(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::LE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc1,
                        Op<T>::u(IVar1), *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::LE, loc::sin);
    }
  }

  else
  {
    double xJcc1 = Op<T>::u(IVar1);
    xJcc1 =
        _newton(Op<T>::l(IVar1), Op<T>::l(IVar1), Op<T>::u(IVar1), fct::sinfunc,
                options.ROOT_TOL, options.ROOT_MAXIT, &xJcc1, 0);
    if (mc::isequal(xJcc1, Op<T>::l(IVar1)))
    {
      // Secant between the ends of the range: the function is not concave (convex) over the
      // whole range here, so that a piecewise-linear interpolation through the breakpoints
      // of the operand would not be a valid relaxation
      double const Xk[2] = {Op<T>::l(IVar1), Op<T>::u(IVar1)},
                   Yk[2] = {loc::sin(Xk[0], nullptr, nullptr).first,
                            loc::sin(Xk[1], nullptr, nullptr).first};
      add_semilinear_cuts(VarR->_var->opdef().first, 2, *itVar1->second, Xk,
                          *VarR, Yk, PolCut<T>::LE, 0);
    }
    else
    {
      add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(IVar1), xJcc1, *VarR, Op<T>::l(VarR->_range),
                        Op<T>::u(VarR->_range), PolCut<T>::LE, loc::sin);
    }
  }
}

template <typename T>
inline PolVar<T>
tan(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::tan(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_TAN(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::tan(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::TAN))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  if (!options.ROOT_USE) return;

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    tan(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::tan(x), 1 + mc::sqr(std::tan(x)));
    }
  };

  // -- Convex Portion
  if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::tan, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::tan, 0, 0);
  }
  // -- Concave Portion
  else if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::tan, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::tan, 0, 0);
  }
  // -- Nonconvex/Nonconcave Portion
  else
  {
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS =
            itVar1->second
                ->create_subdiv(Op<T>::l(itVar1->second->_range),
                                Op<T>::u(itVar1->second->_range))
                .size();
        if (NKNOTS > 2)
        {
          struct dc
          {
            static std::pair<double, double>
            tan1(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x < 0 ? std::tan(x) - x : 0.,
                                    x < 0 ? mc::sqr(std::tan(x)) : 0.);
            }
            static std::pair<double, double>
            tan2(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x > 0 ? std::tan(x) - x : 0.,
                                    x > 0 ? mc::sqr(std::tan(x)) : 0.);
            }
          };
          PolVar<T>* Var3 = _append_aux(
              Op<T>::tan(itVar1->second->_range) - itVar1->second->_range,
              true);
          PolVar<T>* Var4 = _append_aux(
              Op<T>::tan(itVar1->second->_range) - itVar1->second->_range,
              true);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var3,
                              PolCut<T>::GE, dc::tan1, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var3,
                            Op<T>::l(VarR->_range), 0., PolCut<T>::LE, dc::tan1,
                            0, 0);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var4,
                              PolCut<T>::LE, dc::tan2, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var4, 0.,
                            Op<T>::u(VarR->_range), PolCut<T>::GE, dc::tan2, 0,
                            0);
          add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
                  *Var3, -1., *Var4, -1., *itVar1->second, -1.);
          break;
        }
        // No break in order to append other "normal" cuts
      }
      case PolImg<T>::Options::NONE:
      default:
      {
        struct fct
        {
          static std::pair<double, double>
          tanfunc(const double x, const double* rusr, const int* iusr)
          {
            return std::make_pair(
                // f(z) = (z-a)-(tan(z)-tan(a))/(1+tan(z)^2) = 0
                (x - (*rusr)) -
                    (std::tan(x) - std::tan(*rusr)) / (1. + sqr(std::tan(x))),
                // f'(z) = (tan(z)-tan(a))/(1+tan(z)^2)*2*tan(z)
                2. * std::tan(x) / (1. + sqr(std::tan(x))) *
                    (std::tan(x) - std::tan(*rusr)));
          }
        };
        // Cuts form above
        double xJcc = Op<T>::u(itVar1->second->_range);
        xJcc        = _newton(Op<T>::l(itVar1->second->_range),
                              Op<T>::l(itVar1->second->_range), 0., fct::tanfunc,
                              options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        if (mc::isequal(xJcc, Op<T>::l(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::LE, loc::tan, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range), xJcc, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::LE, loc::tan, 0, 0);
        // Cuts from below
        double xJcv = Op<T>::l(itVar1->second->_range);
        xJcv        = _newton(Op<T>::u(itVar1->second->_range), 0.,
                              Op<T>::u(itVar1->second->_range), fct::tanfunc,
                              options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        if (mc::isequal(xJcv, Op<T>::u(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::GE, loc::tan, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcv,
                            Op<T>::u(itVar1->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::GE, loc::tan, 0, 0);
        break;
      }
    }
  }
}

template <typename T>
inline PolVar<T>
acos(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::acos(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_ACOS(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::acos(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::ACOS))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  if (!options.ROOT_USE) return;

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    acos(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::acos(x), -1. / std::sqrt(1. - x * x));
    }
  };

  // -- Convex Portion
  if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::acos, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::acos, 0, 0);
  }
  // -- Concave Portion
  else if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::acos, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::acos, 0, 0);
  }
  // -- Nonconvex/Nonconcave Portion
  else
  {
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS =
            itVar1->second
                ->create_subdiv(Op<T>::l(itVar1->second->_range),
                                Op<T>::u(itVar1->second->_range))
                .size();
        if (NKNOTS > 2)
        {
          struct dc
          {
            static std::pair<double, double>
            acos1(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(
                  x < 0 ? std::acos(x) + x - PI / 4. : PI / 4.,
                  x < 0 ? 1. - 1. / std::sqrt(1. - x * x) : 0.);
            }
            static std::pair<double, double>
            acos2(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(
                  x > 0 ? std::acos(x) + x - PI / 4. : PI / 4.,
                  x > 0 ? 1. - 1. / std::sqrt(1. - x * x) : 0.);
            }
          };
          PolVar<T>* Var3 = _append_aux(Op<T>::acos(itVar1->second->_range) +
                                            itVar1->second->_range - PI / 4.,
                                        true);
          PolVar<T>* Var4 = _append_aux(Op<T>::acos(itVar1->second->_range) +
                                            itVar1->second->_range - PI / 4.,
                                        true);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var3,
                              PolCut<T>::LE, dc::acos1, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var3, PI / 4.,
                            Op<T>::u(Var3->_range), PolCut<T>::GE, dc::acos1, 0,
                            0);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var4,
                              PolCut<T>::GE, dc::acos2, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var4,
                            Op<T>::l(Var4->_range), PI / 4., PolCut<T>::LE,
                            dc::acos2, 0, 0);
          add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
                  *Var3, -1., *Var4, -1., *itVar1->second, 1.);
          break;
        }
        // No break in order to append other "normal" cuts
      }
      case PolImg<T>::Options::NONE:
      default:
      {
        struct fct
        {
          static double
          acosfunc(const double x, const double* rusr, const int* iusr)
          {  // f(z) = z-a+sqrt(1-z^2)*(acos(z)-acos(a)) = 0
            return x - (*rusr) +
                   std::sqrt(1. - x * x) * (std::acos(x) - std::acos(*rusr));
          }
        };
        // Cuts form below
        double xJcv = Op<T>::u(itVar1->second->_range);
        try
        {
          xJcv = _secant(0., Op<T>::l(itVar1->second->_range),
                         Op<T>::l(itVar1->second->_range), 0., fct::acosfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        catch (...)
        {
          xJcv = _goldsect(Op<T>::l(itVar1->second->_range), 0., fct::acosfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        if (mc::isequal(xJcv, Op<T>::l(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::GE, loc::acos, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range), xJcv, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::GE, loc::acos, 0, 0);
        // Cuts from above
        double xJcc = Op<T>::l(itVar1->second->_range);
        try
        {
          xJcc = _secant(0., Op<T>::u(itVar1->second->_range), 0.,
                         Op<T>::u(itVar1->second->_range), fct::acosfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        catch (...)
        {
          xJcc = _goldsect(0., Op<T>::u(itVar1->second->_range), fct::acosfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        if (mc::isequal(xJcc, Op<T>::u(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::LE, loc::acos, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc,
                            Op<T>::u(itVar1->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::LE, loc::acos, 0, 0);
        break;
      }
    }
  }
}

template <typename T>
inline PolVar<T>
asin(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::asin(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_ASIN(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::asin(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::ASIN))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  if (!options.ROOT_USE) return;

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    asin(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::asin(x), 1 / std::sqrt(1 - x * x));
    }
  };

  // -- Convex Portion
  if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::asin, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::asin, 0, 0);
  }
  // -- Concave Portion
  else if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::asin, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::asin, 0, 0);
  }
  // -- Nonconvex/Nonconcave Portion
  else
  {
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS =
            itVar1->second
                ->create_subdiv(Op<T>::l(itVar1->second->_range),
                                Op<T>::u(itVar1->second->_range))
                .size();
        if (NKNOTS > 2)
        {
          struct dc
          {
            static std::pair<double, double>
            asin1(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(
                  x < 0 ? std::asin(x) - x : 0.,
                  x < 0 ? 1. / std::sqrt(1. - x * x) - 1. : 0.);
            }
            static std::pair<double, double>
            asin2(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(
                  x > 0 ? std::asin(x) - x : 0.,
                  x > 0 ? 1. / std::sqrt(1. - x * x) - 1. : 0.);
            }
          };
          PolVar<T>* Var3 = _append_aux(
              Op<T>::asin(itVar1->second->_range) - itVar1->second->_range,
              true);
          PolVar<T>* Var4 = _append_aux(
              Op<T>::asin(itVar1->second->_range) - itVar1->second->_range,
              true);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var3,
                              PolCut<T>::GE, dc::asin1, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var3,
                            Op<T>::l(Var3->_range), 0., PolCut<T>::LE,
                            dc::asin1, 0, 0);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var4,
                              PolCut<T>::LE, dc::asin2, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var4, 0.,
                            Op<T>::u(Var4->_range), PolCut<T>::GE, dc::asin2, 0,
                            0);
          add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
                  *Var3, -1., *Var4, -1., *itVar1->second, -1.);
          break;
        }
        // No break in order to append other "normal" cuts
      }
      case PolImg<T>::Options::NONE:
      default:
      {
        struct fct
        {
          static double
          asinfunc(const double x, const double* rusr, const int* iusr)
          {  // f(z) = z-a-sqrt(1-z^2)*(asin(z)-asin(a)) = 0
            return x - (*rusr) -
                   std::sqrt(1. - x * x) * (std::asin(x) - std::asin(*rusr));
          }
        };
        // Cuts form above
        double xJcc = Op<T>::u(itVar1->second->_range);
        try
        {
          xJcc = _secant(0., Op<T>::l(itVar1->second->_range),
                         Op<T>::l(itVar1->second->_range), 0., fct::asinfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        catch (...)
        {
          xJcc = _goldsect(Op<T>::l(itVar1->second->_range), 0., fct::asinfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        if (mc::isequal(xJcc, Op<T>::l(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::LE, loc::asin, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range), xJcc, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::LE, loc::asin, 0, 0);
        // Cuts from below
        double xJcv = Op<T>::l(itVar1->second->_range);
        try
        {
          xJcv = _secant(0., Op<T>::u(itVar1->second->_range), 0.,
                         Op<T>::u(itVar1->second->_range), fct::asinfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        catch (...)
        {
          xJcv = _goldsect(0., Op<T>::u(itVar1->second->_range), fct::asinfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        if (mc::isequal(xJcv, Op<T>::u(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::GE, loc::asin, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcv,
                            Op<T>::u(itVar1->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::GE, loc::asin, 0, 0);
        break;
      }
    }
  }
}

template <typename T>
inline PolVar<T>
atan(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::atan(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_ATAN(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::atan(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::ATAN))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  if (!options.ROOT_USE) return;

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    atan(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::atan(x), 1. / (1. + x * x));
    }
  };

  // -- Convex Portion
  if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::atan, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::atan, 0, 0);
  }
  // -- Concave Portion
  else if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::atan, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::atan, 0, 0);
  }
  // -- Nonconvex/Nonconcave Portion
  else
  {
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS =
            itVar1->second
                ->create_subdiv(Op<T>::l(itVar1->second->_range),
                                Op<T>::u(itVar1->second->_range))
                .size();
        if (NKNOTS > 2)
        {
          struct dc
          {
            static std::pair<double, double>
            atan1(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x < 0 ? std::atan(x) - x : 0.,
                                    x < 0 ? 1. / (1. + x * x) - 1. : 0.);
            }
            static std::pair<double, double>
            atan2(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x > 0 ? std::atan(x) - x : 0.,
                                    x > 0 ? 1. / (1. + x * x) - 1. : 0.);
            }
          };
          PolVar<T>* Var3 = _append_aux(
              Op<T>::atan(itVar1->second->_range) - itVar1->second->_range,
              true);
          PolVar<T>* Var4 = _append_aux(
              Op<T>::atan(itVar1->second->_range) - itVar1->second->_range,
              true);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var3,
                              PolCut<T>::LE, dc::atan1, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var3, 0.,
                            Op<T>::u(Var3->_range), PolCut<T>::GE, dc::atan1, 0,
                            0);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var4,
                              PolCut<T>::GE, dc::atan2, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var4,
                            Op<T>::l(Var4->_range), 0., PolCut<T>::LE,
                            dc::atan2, 0, 0);
          add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
                  *Var3, -1., *Var4, -1., *itVar1->second, -1.);
          break;
        }
        // No break in order to append other "normal" cuts
      }
      case PolImg<T>::Options::NONE:
      default:
      {
        struct fct
        {
          static double
          atanfunc(const double x, const double* rusr, const int* iusr)
          {  // f(z) = z-a-(1+z^2)*(atan(z)-atan(a)) = 0
            return x - (*rusr) -
                   (1. + x * x) * (std::atan(x) - std::atan(*rusr));
          }
        };
        // Cuts form below
        double xJcv = Op<T>::u(itVar1->second->_range);
        try
        {
          xJcv = _secant(0., Op<T>::l(itVar1->second->_range),
                         Op<T>::l(itVar1->second->_range), 0., fct::atanfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        catch (...)
        {
          xJcv = _goldsect(Op<T>::l(itVar1->second->_range), 0., fct::atanfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        if (mc::isequal(xJcv, Op<T>::l(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::GE, loc::atan, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range), xJcv, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::GE, loc::atan, 0, 0);
        // Cuts from above
        double xJcc = Op<T>::l(itVar1->second->_range);
        try
        {
          xJcc = _secant(0., Op<T>::u(itVar1->second->_range), 0.,
                         Op<T>::u(itVar1->second->_range), fct::atanfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        catch (...)
        {
          xJcc = _goldsect(0., Op<T>::u(itVar1->second->_range), fct::atanfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        if (mc::isequal(xJcc, Op<T>::u(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::LE, loc::atan, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc,
                            Op<T>::u(itVar1->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::LE, loc::atan, 0, 0);
        break;
      }
    }
  }
}

template <typename T>
inline PolVar<T>
cosh(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::cosh(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_COSH(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::cosh(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::COSH))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    cosh(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::cosh(x), std::sinh(x));
    }
  };
  add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                      loc::cosh);
  add_sandwich_cuts(
      VarR->_var->opdef().first, *itVar1->second,
      Op<T>::l(itVar1->second->_range), Op<T>::u(itVar1->second->_range), *VarR,
      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range), PolCut<T>::GE, loc::cosh);
}

template <typename T>
inline PolVar<T>
sinh(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::sinh(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_SINH(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::sinh(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::SINH))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  if (!options.ROOT_USE) return;

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    sinh(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::sinh(x), std::cosh(x));
    }
  };

  // -- Convex Portion
  if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::sinh, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::sinh, 0, 0);
  }
  // -- Concave Portion
  else if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::sinh, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::sinh, 0, 0);
  }
  // -- Nonconvex/Nonconcave Portion
  else
  {
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS =
            itVar1->second
                ->create_subdiv(Op<T>::l(itVar1->second->_range),
                                Op<T>::u(itVar1->second->_range))
                .size();
        if (NKNOTS > 2)
        {
          struct dc
          {
            static std::pair<double, double>
            sinh1(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x < 0 ? std::sinh(x) - x : 0.,
                                    x < 0 ? std::cosh(x) - 1. : 0.);
            }
            static std::pair<double, double>
            sinh2(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x > 0 ? std::sinh(x) - x : 0.,
                                    x > 0 ? std::cosh(x) - 1. : 0.);
            }
          };
          PolVar<T>* Var3 =
              _append_aux(Op<T>::sinh(itVar1->second->_range), true);
          PolVar<T>* Var4 =
              _append_aux(Op<T>::sinh(itVar1->second->_range), true);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var3,
                              PolCut<T>::GE, dc::sinh1, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var3,
                            Op<T>::l(VarR->_range), 0., PolCut<T>::LE,
                            dc::sinh1, 0, 0);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var4,
                              PolCut<T>::LE, dc::sinh2, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var4, 0.,
                            Op<T>::u(VarR->_range), PolCut<T>::GE, dc::sinh2, 0,
                            0);
          add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
                  *Var3, -1., *Var4, -1., *itVar1->second, -1.);
          break;
        }
        // No break in order to append other "normal" cuts
      }
      case PolImg<T>::Options::NONE:
      default:
      {
        struct fct
        {
          static std::pair<double, double>
          sinhfunc(const double x, const double* rusr, const int* iusr)
          {
            return std::make_pair(
                // f(z) = (z-a)*cosh(z)-(sinh(z)-sinh(a)) = 0
                (x - (*rusr)) * std::cosh(x) -
                    (std::sinh(x) - std::sinh(*rusr)),
                // f'(z) = (z-a)*sinh(z)
                (x - (*rusr)) * std::sinh(x));
          }
        };
        // Cuts form above
        double xJcc = Op<T>::u(itVar1->second->_range);
        xJcc        = _newton(Op<T>::l(itVar1->second->_range),
                              Op<T>::l(itVar1->second->_range), 0., fct::sinhfunc,
                              options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        if (mc::isequal(xJcc, Op<T>::l(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::LE, loc::sinh, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range), xJcc, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::LE, loc::sinh, 0, 0);
        // Cuts from below
        double xJcv = Op<T>::l(itVar1->second->_range);
        xJcv        = _newton(Op<T>::u(itVar1->second->_range), 0.,
                              Op<T>::u(itVar1->second->_range), fct::sinhfunc,
                              options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        if (mc::isequal(xJcv, Op<T>::u(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::GE, loc::sinh, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcv,
                            Op<T>::u(itVar1->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::GE, loc::sinh, 0, 0);
        break;
      }
    }
  }
}

template <typename T>
inline PolVar<T>
tanh(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::tanh(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_TANH(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::tanh(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::TANH))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  if (!options.ROOT_USE) return;

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    tanh(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::tanh(x), 1. - sqr(std::tanh(x)));
    }
  };

  // -- Convex Portion
  if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::tanh, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::tanh, 0, 0);
  }
  // -- Concave Portion
  else if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::tanh, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::tanh, 0, 0);
  }
  // -- Nonconvex/Nonconcave Portion
  else
  {
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS =
            itVar1->second
                ->create_subdiv(Op<T>::l(itVar1->second->_range),
                                Op<T>::u(itVar1->second->_range))
                .size();
        if (NKNOTS > 2)
        {
          struct dc
          {
            static std::pair<double, double>
            tanh1(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x < 0 ? std::tanh(x) - x : 0.,
                                    x < 0 ? -sqr(std::tanh(x)) : 0.);
            }
            static std::pair<double, double>
            tanh2(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(x > 0 ? std::tanh(x) - x : 0.,
                                    x > 0 ? -sqr(std::tanh(x)) : 0.);
            }
          };
          PolVar<T>* Var3 = _append_aux(
              Op<T>::tanh(itVar1->second->_range) - itVar1->second->_range,
              true);
          PolVar<T>* Var4 = _append_aux(
              Op<T>::tanh(itVar1->second->_range) - itVar1->second->_range,
              true);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var3,
                              PolCut<T>::LE, dc::tanh1, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var3, 0.,
                            Op<T>::u(Var3->_range), PolCut<T>::GE, dc::tanh1, 0,
                            0);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var4,
                              PolCut<T>::GE, dc::tanh2, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var4,
                            Op<T>::l(Var4->_range), 0., PolCut<T>::LE,
                            dc::tanh2, 0, 0);
          add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
                  *Var3, -1., *Var4, -1., *itVar1->second, -1.);
          break;
        }
        // No break in order to append other "normal" cuts
      }
      case PolImg<T>::Options::NONE:
      default:
      {
        struct fct
        {
          static double
          tanhfunc(const double x, const double* rusr, const int* iusr)
          {  // f(z) = (z-a)*(1-tanh(z)^2)-(tanh(z)-tanh(a)) = 0
            return (x - *rusr) * (1 - sqr(std::tanh(x))) -
                   (std::tanh(x) - std::tanh(*rusr));
          }
        };
        // Cuts form below
        double xJcv = Op<T>::u(itVar1->second->_range);
        try
        {
          xJcv = _secant(0., Op<T>::l(itVar1->second->_range),
                         Op<T>::l(itVar1->second->_range), 0., fct::tanhfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        catch (...)
        {
          xJcv = _goldsect(Op<T>::l(itVar1->second->_range), 0., fct::tanhfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        if (mc::isequal(xJcv, Op<T>::l(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::GE, loc::tanh, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range), xJcv, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::GE, loc::tanh, 0, 0);
        // Cuts from above
        double xJcc = Op<T>::l(itVar1->second->_range);
        try
        {
          xJcc = _secant(0., Op<T>::u(itVar1->second->_range), 0.,
                         Op<T>::u(itVar1->second->_range), fct::tanhfunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        catch (...)
        {
          xJcc = _goldsect(0., Op<T>::u(itVar1->second->_range), fct::tanhfunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        if (mc::isequal(xJcc, Op<T>::u(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::LE, loc::tanh, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc,
                            Op<T>::u(itVar1->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::LE, loc::tanh, 0, 0);
        break;
      }
    }
  }
}

template <typename T>
inline PolVar<T>
erf(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::erf(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_ERF(const PolVar<T>* VarR, FFVar* pVar1)
{
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::erf(pVar1->num().val()), *VarR, 1.);
    return;
  }

  if (options.ALLOW_NLIN.count(FFOp::ERF))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  if (!options.ROOT_USE) return;

  auto itVar1 = _Vars.find(pVar1->id());
  struct loc
  {
    static std::pair<double, double>
    erf(const double x, const double* rusr, const int* iusr)
    {
      return std::make_pair(std::erf(x),
                            2. / std::sqrt(PI) * std::exp(-sqr(x)));
    }
  };

  // -- Convex Portion
  if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::LE,
                        loc::erf, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::GE, loc::erf, 0, 0);
  }
  // -- Concave Portion
  else if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                        Op<T>::l(itVar1->second->_range),
                        Op<T>::u(itVar1->second->_range), *VarR, PolCut<T>::GE,
                        loc::erf, 0, 0);
    add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                      Op<T>::l(itVar1->second->_range),
                      Op<T>::u(itVar1->second->_range), *VarR,
                      Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                      PolCut<T>::LE, loc::erf, 0, 0);
  }
  // -- Nonconvex/Nonconcave Portion
  else
  {
    switch (options.BREAKPOINT_TYPE)
    {
      case PolImg<T>::Options::CONT:
      case PolImg<T>::Options::BIN:
      case PolImg<T>::Options::SOS2:
      {
        const unsigned NKNOTS =
            itVar1->second
                ->create_subdiv(Op<T>::l(itVar1->second->_range),
                                Op<T>::u(itVar1->second->_range))
                .size();
        if (NKNOTS > 2)
        {
          struct dc
          {
            static std::pair<double, double>
            erf1(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(
                  x < 0 ? std::erf(x) - 2. / std::sqrt(PI) * x : 0.,
                  x < 0 ? 2. / std::sqrt(PI) * (std::exp(-sqr(x)) - 1.) : 0.);
            }
            static std::pair<double, double>
            erf2(const double x, const double* rusr, const int* iusr)
            {
              return std::make_pair(
                  x > 0 ? std::erf(x) - 2. / std::sqrt(PI) * x : 0.,
                  x > 0 ? 2. / std::sqrt(PI) * (std::exp(-sqr(x)) - 1.) : 0.);
            }
          };
          PolVar<T>* Var3 =
              _append_aux(Op<T>::erf(itVar1->second->_range) -
                              2. / std::sqrt(PI) * itVar1->second->_range,
                          true);
          PolVar<T>* Var4 =
              _append_aux(Op<T>::erf(itVar1->second->_range) -
                              2. / std::sqrt(PI) * itVar1->second->_range,
                          true);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var3,
                              PolCut<T>::LE, dc::erf1, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var3, 0.,
                            Op<T>::u(Var3->_range), PolCut<T>::GE, dc::erf1, 0,
                            0);
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *Var4,
                              PolCut<T>::GE, dc::erf2, 0, 0);
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range),
                            Op<T>::u(itVar1->second->_range), *Var4,
                            Op<T>::l(Var4->_range), 0., PolCut<T>::LE, dc::erf2,
                            0, 0);
          add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
                  *Var3, -1., *Var4, -1., *itVar1->second, -2. / std::sqrt(PI));
          break;
        }
        // No break in order to append other "normal" cuts
      }
      case PolImg<T>::Options::NONE:
      default:
      {
        struct fct
        {
          static double
          erffunc(const double x, const double* rusr, const int* iusr)
          {  // f(z) = (z-a)*exp(-z^2)-sqrt(pi)/2.*(erf(z)-erf(a)) = 0
            return (x - *rusr) * std::exp(-x * x) -
                   std::sqrt(PI) / 2. * (std::erf(x) - std::erf(*rusr));
          }
        };
        // Cuts form below
        double xJcv = Op<T>::u(itVar1->second->_range);
        try
        {
          xJcv = _secant(0., Op<T>::l(itVar1->second->_range),
                         Op<T>::l(itVar1->second->_range), 0., fct::erffunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        catch (...)
        {
          xJcv = _goldsect(Op<T>::l(itVar1->second->_range), 0., fct::erffunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcv, 0);
        }
        if (mc::isequal(xJcv, Op<T>::l(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::GE, loc::erf, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second,
                            Op<T>::l(itVar1->second->_range), xJcv, *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::GE, loc::erf, 0, 0);
        // Cuts from above
        double xJcc = Op<T>::l(itVar1->second->_range);
        try
        {
          xJcc = _secant(0., Op<T>::u(itVar1->second->_range), 0.,
                         Op<T>::u(itVar1->second->_range), fct::erffunc,
                         options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        catch (...)
        {
          xJcc = _goldsect(0., Op<T>::u(itVar1->second->_range), fct::erffunc,
                           options.ROOT_TOL, options.ROOT_MAXIT, &xJcc, 0);
        }
        if (mc::isequal(xJcc, Op<T>::u(itVar1->second->_range)))
          add_semilinear_cuts(VarR->_var->opdef().first, *itVar1->second,
                              Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range), *VarR,
                              PolCut<T>::LE, loc::erf, 0, 0);
        else
          add_sandwich_cuts(VarR->_var->opdef().first, *itVar1->second, xJcc,
                            Op<T>::u(itVar1->second->_range), *VarR,
                            Op<T>::l(VarR->_range), Op<T>::u(VarR->_range),
                            PolCut<T>::LE, loc::erf, 0, 0);
        break;
      }
    }
  }
}

template <typename T>
inline PolVar<T>
fabs(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::fabs(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_FABS(const PolVar<T>* VarR, FFVar* pVar1)
{
  // Constant operand
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::fabs(pVar1->num().val()), *VarR, 1.);
    return;
  }

  // No relaxation
  if (options.ALLOW_NLIN.count(FFOp::FABS))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());

  // Positive branch only
  if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1.);
    return;
  }

  // Negative branch only
  if (Op<T>::u(itVar1->second->_range) <= 0.)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, 1.);
    return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if (options.BREAKPOINT_TYPE != Options::NONE &&
      itVar1->second
              ->create_subdiv(Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range))
              .size() > 2)
    bkpt_in_range = true;

  // Piecewise-linear (exact) overestimator
  if (options.ALLOW_DISJ.count(FFOp::FABS) || bkpt_in_range)
  {
    const double M1 = 2 * Op<T>::u(itVar1->second->_range);
    const double M2 = -2 * Op<T>::l(itVar1->second->_range);
    PolVar<T>* VarB = _append_aux(Op<T>::zeroone(), false);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, M2, *VarR, 1.,
            *itVar1->second, -1., *VarB, M2);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, 0., *VarR, 1.,
            *itVar1->second, 1., *VarB, -M1);
  }

  // Linear overestimator
  else
  {
    double const XL = Op<T>::l(itVar1->second->_range),
                 XU = Op<T>::u(itVar1->second->_range);
    add_secant_cut(VarR->_var->opdef().first, *itVar1->second, XL, XU, *VarR,
                   std::fabs(XL), std::fabs(XU), PolCut<T>::LE);
  }

  // Linear underestimators
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
          *itVar1->second, -1.);
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
          *itVar1->second, 1.);
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_FABS(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1)
{
  auto itVar1 = _Vars.find(pVar1->id());
  if (!pVar1->cst() &&
      Op<T>::l(itVar1->second->_range) * Op<T>::u(itVar1->second->_range) < 0.)
    return false;
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst())
    pLQ->substitute(VarR, std::fabs(pVar1->num().val()));
  else if (Op<T>::l(itVar1->second->_range) >= 0)
    pLQ->substitute(VarR, 1., itVar1->second);
  else
    pLQ->substitute(VarR, -1., itVar1->second);
  return true;
}

template <typename T>
inline PolVar<T>
fstep(const PolVar<T>& Var1)
{
  FFBase* dag = Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);

  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      Var1._img->_append_var(pFFVarR, Op<T>::fstep(Var1._range), true);
  return *pVarR;
}

template <typename T>
inline void
PolImg<T>::_add_cuts_FSTEP(const PolVar<T>* VarR, FFVar* pVar1)
{
  // Constant operand
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            mc::fstep(pVar1->num().val()), *VarR, 1.);
    return;
  }

  // No relaxation
  if (options.ALLOW_NLIN.count(FFOp::FSTEP))
  {
    auto itVar1 = _Vars.find(pVar1->id());
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second);
    return;
  }

  auto itVar1 = _Vars.find(pVar1->id());

  // Positive branch only
  if (Op<T>::l(itVar1->second->_range) >= 0.)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            mc::fstep(Op<T>::l(itVar1->second->_range)), *VarR, 1.);
    return;
  }

  // Negative branch only
  if (Op<T>::u(itVar1->second->_range) < 0.)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            mc::fstep(Op<T>::u(itVar1->second->_range)), *VarR, 1.);
    return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if (options.BREAKPOINT_TYPE != Options::NONE &&
      itVar1->second
              ->create_subdiv(Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range))
              .size() > 2)
    bkpt_in_range = true;

  // Piecewise-linear under and overestimator
  if (options.ALLOW_DISJ.count(FFOp::FSTEP) || bkpt_in_range)
  {
    PolVar<T>* VarB = _append_aux(Op<T>::zeroone(), false);
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1., *VarB,
            -1.);
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR,
            Op<T>::u(itVar1->second->_range), *itVar1->second, -1., *VarB,
            Op<T>::u(itVar1->second->_range));
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE,
            Op<T>::l(itVar1->second->_range), *itVar1->second, 1., *VarB,
            Op<T>::l(itVar1->second->_range));
    return;
  }

  // Linear under and overestimator
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR,
          Op<T>::u(itVar1->second->_range), *itVar1->second, -1.);
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE,
          Op<T>::l(itVar1->second->_range), *VarR,
          Op<T>::l(itVar1->second->_range), *itVar1->second, 1.);
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_FSTEP(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR,
                         FFVar* pVar1)
{
  auto itVar1 = _Vars.find(pVar1->id());
  if (!pVar1->cst() &&
      Op<T>::l(itVar1->second->_range) * Op<T>::u(itVar1->second->_range) < 0.)
    return false;
  if (!pLQ) pLQ = _append_LQ(VarR);
  if (pVar1->cst())
    pLQ->substitute(VarR, mc::fstep(pVar1->num().val()));
  else
    pLQ->substitute(VarR, mc::fstep(Op<T>::l(itVar1->second->_range)));
  return true;
}

template <typename T>
inline PolVar<T>
min(const PolVar<T>& Var1, const PolVar<T>& Var2)
{
  if (Var1._img && Var2._img && Var1._img != Var2._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = Var1._img ? Var1._img : Var2._img;
  FFBase* dag    = Var1._var->cst() ? Var2._var->dag() : Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      img->_append_var(pFFVarR, Op<T>::min(Var1.range(), Var2.range()), true);
  return *pVarR;
}
/*
template <typename T> inline void
PolImg<T>::_add_cuts_MINF
( const PolVar<T>*VarR, FFVar*pVar1, FFVar*pVar2 )
{
  // Both operands constant
  if( pVar1->cst() && pVar2->cst() ){
    add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, std::min(
pVar1->num().val(), pVar2->num().val() ), *VarR, 1. ); return;
  }

  // No relaxation
  it_Vars itVar1, itVar2;
  if( options.ALLOW_NLIN.count( FFOp::MINF ) ){
    if( pVar1->cst() ){
      itVar2 = _Vars.find( pVar2->id() );
      add_cut( VarR->_var->opdef().first, *VarR, *itVar2->second,
pVar1->num().val() );
    }
    else if( pVar2->cst() ){
      itVar1 = _Vars.find( pVar1->id() );
      add_cut( VarR->_var->opdef().first, *VarR, *itVar1->second,
pVar2->num().val() );
    }
    else{
      itVar1 = _Vars.find( pVar1->id() );
      itVar2 = _Vars.find( pVar2->id() );
      add_cut( VarR->_var->opdef().first, *VarR, *itVar1->second,
*itVar2->second );
    }
    return;
  }

  // Set big-M values
  double M1 = 0., M2 = 0.;
  if( pVar1->cst() ){
    itVar2 = _Vars.find( pVar2->id() );
    M1 = pVar1->num().val() - Op<T>::l(itVar2->second->_range);
    M2 = Op<T>::u(itVar2->second->_range) - pVar1->num().val();
  }
  else if( pVar2->cst() ){
    itVar1 = _Vars.find( pVar1->id() );
    M1 = Op<T>::u(itVar1->second->_range) - pVar2->num().val();
    M2 = pVar2->num().val() - Op<T>::l(itVar1->second->_range);
  }
  else{
    itVar1 = _Vars.find( pVar1->id() );
    itVar2 = _Vars.find( pVar2->id() );
    M1 = Op<T>::u(itVar1->second->_range) - Op<T>::l(itVar2->second->_range);
    M2 = Op<T>::u(itVar2->second->_range) - Op<T>::l(itVar1->second->_range);
  }

  // Special cases
  if( M1 <= 0 ){
    if( pVar1->cst() )
      add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, pVar1->num().val(),
*VarR, 1. ); else add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, 0.,
*VarR, 1., *itVar1->second, -1. ); return;
  }
  if( M2 <= 0 ){
    if( pVar2->cst() )
      add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, pVar2->num().val(),
*VarR, 1. ); else add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, 0.,
*VarR, 1., *itVar2->second, -1. ); return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if( options.BREAKPOINT_TYPE != Options::NONE
    && ( itVar1->second->create_subdiv( Op<T>::l(itVar1->second->_range),
Op<T>::u(itVar1->second->_range) ).size() > 2
      || itVar2->second->create_subdiv( Op<T>::l(itVar2->second->_range),
Op<T>::u(itVar2->second->_range) ).size() > 2 ) ) bkpt_in_range = true;

  // Piecewise-linear underestimator and linear overestimator
  if( options.ALLOW_DISJ.count( FFOp::MINF ) || bkpt_in_range ){
    PolVar<T>* VarB = _append_aux( Op<T>::zeroone(), false );
    if( pVar1->cst() ){
      add_cut( VarR->_var->opdef().first, PolCut<T>::LE, pVar1->num().val(),
*VarR, 1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE,
pVar1->num().val()-M1, *VarR, 1., *VarB, -M1 );
    }
    else{
      add_cut( VarR->_var->opdef().first, PolCut<T>::LE, 0.,  *VarR, 1.,
*itVar1->second, -1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE, -M1,
*VarR, 1., *itVar1->second, -1., *VarB, -M1 );
    }
    if( pVar2->cst() ){
      add_cut( VarR->_var->opdef().first, PolCut<T>::LE, pVar2->num().val(),
*VarR, 1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE,
pVar2->num().val(), *VarR, 1., *VarB, M2 );
    }
    else{
      add_cut( VarR->_var->opdef().first, PolCut<T>::LE, 0., *VarR, 1.,
*itVar2->second, -1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE, 0.,
*VarR, 1., *itVar2->second, -1., *VarB,  M2 );
    }
    return;
  }

  // Linear underestimator and overestimator
  PolVar<T>* Var3 = _append_aux( itVar2->second->_range -
itVar1->second->_range, true ); add_cut( VarR->_var->opdef().first,
PolCut<T>::EQ, 0., *Var3, 1., *itVar1->second, 1., *itVar2->second, -1. );
  PolVar<T>* Var4 = _append_aux( Op<T>::fabs( Var3->_range ), true );
  double V3L = Op<T>::l(Var3->_range),
         V3D = Op<T>::diam(Var3->_range),
         V4L = std::fabs(Op<T>::l(Var3->_range)),
         V4R = std::fabs(Op<T>::u(Var3->_range))-V4L;
  add_cut( VarR->_var->opdef().first, PolCut<T>::GE, V4R*V3L-V3D*V4L, *Var4,
-V3D, *Var3, V4R ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE, 0.,
*Var4, 1., *Var3,  -1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE, 0.,
*Var4, 1., *Var3,   1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, 0.,
*itVar1->second, 1., *itVar2->second, 1., *Var4, -1., *VarR, -2. );
}
*/

template <typename T>
inline void
PolImg<T>::_add_cuts_MINF(const PolVar<T>* VarR, FFVar* pVar1, FFVar* pVar2)
{
  // Two constant operands
  if (pVar1->cst() && pVar2->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::min(pVar1->num().val(), pVar2->num().val()), *VarR, 1.);
    return;
  }

  // One constant operand
  if (pVar1->cst()) return _add_cuts_MINF(VarR, pVar2, pVar1->num().val());
  if (pVar2->cst()) return _add_cuts_MINF(VarR, pVar1, pVar2->num().val());

  it_Vars itVar1 = _Vars.find(pVar1->id());
  it_Vars itVar2 = _Vars.find(pVar2->id());
  assert(itVar1 != _Vars.cend() && itVar2 != _Vars.cend());

  // No relaxation
  if (options.ALLOW_NLIN.count(FFOp::MINF))
  {
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second, *itVar2->second);
    return;
  }

  // Set big-M values
  double const M1 = Op<T>::u(itVar1->second->_range) -
                    Op<T>::l(itVar2->second->_range),
               M2 = Op<T>::u(itVar2->second->_range) -
                    Op<T>::l(itVar1->second->_range);

  // Special cases
  if (M1 <= 0)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1.);
    return;
  }
  if (M2 <= 0)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar2->second, -1.);
    return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if (options.BREAKPOINT_TYPE != Options::NONE &&
      (itVar1->second
               ->create_subdiv(Op<T>::l(itVar1->second->_range),
                               Op<T>::u(itVar1->second->_range))
               .size() > 2 ||
       itVar2->second
               ->create_subdiv(Op<T>::l(itVar2->second->_range),
                               Op<T>::u(itVar2->second->_range))
               .size() > 2))
    bkpt_in_range = true;

  // Piecewise-linear underestimator and linear overestimator
  if (options.ALLOW_DISJ.count(FFOp::MINF) || bkpt_in_range)
  {
    PolVar<T>* VarB = _append_aux(Op<T>::zeroone(), false);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, 0., *VarR, 1.,
            *itVar1->second, -1.);
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, -M1, *VarR, 1.,
            *itVar1->second, -1., *VarB, -M1);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, 0., *VarR, 1.,
            *itVar2->second, -1.);
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
            *itVar2->second, -1., *VarB, M2);
    return;
  }

  // Linear underestimator and overestimator
  PolVar<T>* Var3 =
      _append_aux(itVar2->second->_range - itVar1->second->_range, true);
  add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *Var3, 1.,
          *itVar1->second, 1., *itVar2->second, -1.);
  PolVar<T>* Var4 = _append_aux(Op<T>::fabs(Var3->_range), true);
  double V3L = Op<T>::l(Var3->_range), V3D = Op<T>::diam(Var3->_range),
         V4L = std::fabs(Op<T>::l(Var3->_range)),
         V4R = std::fabs(Op<T>::u(Var3->_range)) - V4L;
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, V4R * V3L - V3D * V4L,
          *Var4, -V3D, *Var3, V4R);
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *Var4, 1., *Var3, -1.);
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *Var4, 1., *Var3, 1.);
  add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *itVar1->second, 1.,
          *itVar2->second, 1., *Var4, -1., *VarR, -2.);
}

template <typename T>
inline void
PolImg<T>::_add_cuts_MINF(PolVar<T> const* VarR, FFVar* pVar1,
                          double const& Cst2)
{
  // Both operands constant
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::min(pVar1->num().val(), Cst2), *VarR, 1.);
    return;
  }

  it_Vars itVar1 = _Vars.find(pVar1->id());
  assert(itVar1 != _Vars.cend());

  // No relaxation
  if (options.ALLOW_NLIN.count(FFOp::MINF))
  {
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second, Cst2);
    return;
  }

  // Set big-M values
  double const L  = Op<T>::l(itVar1->second->_range),
               M1 = Op<T>::u(itVar1->second->_range) - Cst2, M2 = Cst2 - L;

  // Special cases
  if (M1 <= 0)
  {
    // std::cout << "adding min cut M1<=0\n";
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1.);
    return;
  }
  if (M2 <= 0)
  {
    // std::cout << "adding min cut M2<=0\n";
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, Cst2, *VarR, 1.);
    return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if (options.BREAKPOINT_TYPE != Options::NONE &&
      itVar1->second
              ->create_subdiv(Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range))
              .size() > 2)
    bkpt_in_range = true;

  // Piecewise-linear underestimator and linear overestimator
  if (options.ALLOW_DISJ.count(FFOp::MINF) || bkpt_in_range)
  {
    PolVar<T>* VarB = _append_aux(Op<T>::zeroone(), false);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, 0., *VarR, 1.,
            *itVar1->second, -1.);
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, -M1, *VarR, 1.,
            *itVar1->second, -1., *VarB, -M1);
    // Upper bound Cst2 implicitely enforced through range of VarR
    // add_cut( VarR->_var->opdef().first, PolCut<T>::LE, Cst2, *VarR, 1. );
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, Cst2, *VarR, 1., *VarB,
            M2);
    return;
  }

  // Linear underestimator and overestimator
  // Upper bound Cst2 implicitely enforced through range of VarR
  // add_cut( VarR->_var->opdef().first, PolCut<T>::LE, Cst2, *VarR, 1. );
  add_cut(VarR->_var->opdef().first, PolCut<T>::LE, 0., *VarR, 1.,
          *itVar1->second, -1.);
  double const D = Op<T>::diam(itVar1->second->_range);
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, M1 * L, *VarR, D,
          *itVar1->second, -M2);
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_MINF(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                        FFVar* pVar2)
{
  if (pVar1->cst() && pVar2->cst())
  {
    if (!pLQ) pLQ = _append_LQ(VarR);
    pLQ->substitute(VarR, std::min(pVar1->num().val(), pVar2->num().val()));
    return true;
  }

  if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    if (pVar1->num().val() < Op<T>::l(itVar2->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, pVar1->num().val());
      return true;
    }
    else if (pVar1->num().val() > Op<T>::u(itVar2->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, 1., itVar2->second);
      return true;
    }
    return false;
  }

  if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    if (pVar2->num().val() < Op<T>::l(itVar1->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, pVar2->num().val());
      return true;
    }
    else if (pVar2->num().val() > Op<T>::u(itVar1->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, 1., itVar1->second);
      return true;
    }
    return false;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  auto itVar2 = _Vars.find(pVar2->id());
  if (Op<T>::u(itVar1->second->_range) < Op<T>::l(itVar2->second->_range))
  {
    if (!pLQ) pLQ = _append_LQ(VarR);
    pLQ->substitute(VarR, 1., itVar1->second);
    return true;
  }
  else if (Op<T>::l(itVar1->second->_range) > Op<T>::u(itVar2->second->_range))
  {
    if (!pLQ) pLQ = _append_LQ(VarR);
    pLQ->substitute(VarR, 1., itVar2->second);
    return true;
  }
  return false;
}

template <typename T>
inline PolVar<T>
max(const PolVar<T>& Var1, const PolVar<T>& Var2)
{
  if (Var1._img && Var2._img && Var1._img != Var2._img)
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::ENVMIS);
  PolImg<T>* img = Var1._img ? Var1._img : Var2._img;
  FFBase* dag    = Var1._var->cst() ? Var2._var->dag() : Var1._var->dag();
  if (!dag || !dag->curOp())
    throw typename PolImg<T>::Exceptions(PolImg<T>::Exceptions::NOTALLOWED);
  FFVar* pFFVarR = dag->curOp()->varout[0];
  PolVar<T>* pVarR =
      img->_append_var(pFFVarR, Op<T>::max(Var1.range(), Var2.range()), true);
  return *pVarR;
}
/*
template <typename T> inline void
PolImg<T>::_add_cuts_MAXF
( const PolVar<T>*VarR, FFVar*pVar1, FFVar*pVar2 )
{
  // Both operands constant
  if( pVar1->cst() && pVar2->cst() ){
    add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, std::max(
pVar1->num().val(), pVar2->num().val() ), *VarR, 1. ); return;
  }

  // No relaxation
  it_Vars itVar1, itVar2;
  if( options.ALLOW_NLIN.count( FFOp::MAXF ) ){
    if( pVar1->cst() ){
      itVar2 = _Vars.find( pVar2->id() );
      add_cut( VarR->_var->opdef().first, *VarR, *itVar2->second,
pVar1->num().val() );
    }
    else if( pVar2->cst() ){
      itVar1 = _Vars.find( pVar1->id() );
      add_cut( VarR->_var->opdef().first, *VarR, *itVar1->second,
pVar2->num().val() );
    }
    else{
      itVar1 = _Vars.find( pVar1->id() );
      itVar2 = _Vars.find( pVar2->id() );
      add_cut( VarR->_var->opdef().first, *VarR, *itVar1->second,
*itVar2->second );
    }
    return;
  }

  // Set big-M values
  double M1 = 0., M2 = 0.;
  if( pVar1->cst() ){
    itVar2 = _Vars.find( pVar2->id() );
    M1 = pVar1->num().val() - Op<T>::l(itVar2->second->_range);
    M2 = Op<T>::u(itVar2->second->_range) - pVar1->num().val();
  }
  else if( pVar2->cst() ){
    itVar1 = _Vars.find( pVar1->id() );
    M1 = Op<T>::u(itVar1->second->_range) - pVar2->num().val();
    M2 = pVar2->num().val() - Op<T>::l(itVar1->second->_range);
  }
  else{
    itVar1 = _Vars.find( pVar1->id() );
    itVar2 = _Vars.find( pVar2->id() );
    M1 = Op<T>::u(itVar1->second->_range) - Op<T>::l(itVar2->second->_range);
    M2 = Op<T>::u(itVar2->second->_range) - Op<T>::l(itVar1->second->_range);
  }

  // Special cases
  if( M1 <= 0 ){
    if( pVar2->cst() )
      add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, pVar2->num().val(),
*VarR, 1. ); else add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, 0.,
*VarR, 1., *itVar2->second, -1. ); return;
  }
  if( M2 <= 0 ){
    if( pVar1->cst() )
      add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, pVar1->num().val(),
*VarR, 1. ); else add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, 0.,
*VarR, 1., *itVar1->second, -1. ); return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if( options.BREAKPOINT_TYPE != Options::NONE
    && ( itVar1->second->create_subdiv( Op<T>::l(itVar1->second->_range),
Op<T>::u(itVar1->second->_range) ).size() > 2
      || itVar2->second->create_subdiv( Op<T>::l(itVar2->second->_range),
Op<T>::u(itVar2->second->_range) ).size() > 2 ) ) bkpt_in_range = true;

  // Linear underestimator and piecewise-linear overestimator
  if( options.ALLOW_DISJ.count( FFOp::MAXF ) || bkpt_in_range ){
    PolVar<T>* VarB = _append_aux( Op<T>::zeroone(), false );
    if( pVar1->cst() ){
      add_cut( VarR->_var->opdef().first, PolCut<T>::GE, pVar1->num().val(),
*VarR, 1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::LE,
pVar1->num().val()-M2, *VarR, 1., *VarB, M2 );
    }
    else{
      add_cut( VarR->_var->opdef().first, PolCut<T>::GE, 0.,  *VarR, 1.,
*itVar1->second, -1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::LE, M2,
*VarR, 1., *itVar1->second, -1., *VarB, M2 );
    }
    if( pVar2->cst() ){
      add_cut( VarR->_var->opdef().first, PolCut<T>::GE, pVar2->num().val(),
*VarR, 1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::LE,
pVar2->num().val(), *VarR, 1., *VarB, -M1 );
    }
    else{
      add_cut( VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
*itVar2->second, -1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::LE, 0.,
*VarR, 1., *itVar2->second, -1., *VarB,  -M1 );
    }
    return;
  }

  // Linear underestimator and overestimator
  PolVar<T>* Var3 = _append_aux( itVar2->second->_range -
itVar1->second->_range, true ); add_cut( VarR->_var->opdef().first,
PolCut<T>::EQ, 0., *Var3, 1., *itVar1->second, 1., *itVar2->second, -1. );
  PolVar<T>* Var4 = _append_aux( Op<T>::fabs( Var3->_range ), true );
  double V3L = Op<T>::l(Var3->_range),
         V3D = Op<T>::diam(Var3->_range),
         V4L = std::fabs(Op<T>::l(Var3->_range)),
         V4R = std::fabs(Op<T>::u(Var3->_range))-V4L;
  add_cut( VarR->_var->opdef().first, PolCut<T>::GE, V4R*V3L-V3D*V4L, *Var4,
-V3D, *Var3, V4R ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE, 0.,
*Var4, 1., *Var3,  -1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::GE, 0.,
*Var4, 1., *Var3,   1. ); add_cut( VarR->_var->opdef().first, PolCut<T>::EQ, 0.,
*itVar1->second, 1., *itVar2->second, 1., *Var4, 1., *VarR, -2. );
}
*/
template <typename T>
inline void
PolImg<T>::_add_cuts_MAXF(PolVar<T> const* VarR, FFVar* pVar1, FFVar* pVar2)
{
  // Two constant operands
  if (pVar1->cst() && pVar2->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::max(pVar1->num().val(), pVar2->num().val()), *VarR, 1.);
    return;
  }

  // One constant operand
  if (pVar1->cst()) return _add_cuts_MAXF(VarR, pVar2, pVar1->num().val());
  if (pVar2->cst()) return _add_cuts_MAXF(VarR, pVar1, pVar2->num().val());

  it_Vars itVar1 = _Vars.find(pVar1->id());
  it_Vars itVar2 = _Vars.find(pVar2->id());
  assert(itVar1 != _Vars.cend() && itVar2 != _Vars.cend());

  // No relaxation
  if (options.ALLOW_NLIN.count(FFOp::MAXF))
  {
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second, *itVar2->second);
    return;
  }

  // Set big-M values
  double const M1 = Op<T>::u(itVar1->second->_range) -
                    Op<T>::l(itVar2->second->_range),
               M2 = Op<T>::u(itVar2->second->_range) -
                    Op<T>::l(itVar1->second->_range);

  // Special cases
  if (M1 <= 0)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar2->second, -1.);
    return;
  }
  if (M2 <= 0)
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1.);
    return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if (options.BREAKPOINT_TYPE != Options::NONE &&
      (itVar1->second
               ->create_subdiv(Op<T>::l(itVar1->second->_range),
                               Op<T>::u(itVar1->second->_range))
               .size() > 2 ||
       itVar2->second
               ->create_subdiv(Op<T>::l(itVar2->second->_range),
                               Op<T>::u(itVar2->second->_range))
               .size() > 2))
    bkpt_in_range = true;

  // Linear underestimator and piecewise-linear overestimator
  if (options.ALLOW_DISJ.count(FFOp::MAXF) || bkpt_in_range)
  {
    PolVar<T>* VarB = _append_aux(Op<T>::zeroone(), false);
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
            *itVar1->second, -1.);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, M2, *VarR, 1.,
            *itVar1->second, -1., *VarB, M2);
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
            *itVar2->second, -1.);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, 0., *VarR, 1.,
            *itVar2->second, -1., *VarB, -M1);
    return;
  }

  // Linear underestimator and overestimator
  PolVar<T>* Var3 =
      _append_aux(itVar2->second->_range - itVar1->second->_range, true);
  add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *Var3, 1.,
          *itVar1->second, 1., *itVar2->second, -1.);
  PolVar<T>* Var4 = _append_aux(Op<T>::fabs(Var3->_range), true);
  double V3L = Op<T>::l(Var3->_range), V3D = Op<T>::diam(Var3->_range),
         V4L = std::fabs(Op<T>::l(Var3->_range)),
         V4R = std::fabs(Op<T>::u(Var3->_range)) - V4L;
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, V4R * V3L - V3D * V4L,
          *Var4, -V3D, *Var3, V4R);
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *Var4, 1., *Var3, -1.);
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *Var4, 1., *Var3, 1.);
  add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *itVar1->second, 1.,
          *itVar2->second, 1., *Var4, 1., *VarR, -2.);
}

template <typename T>
inline void
PolImg<T>::_add_cuts_MAXF(PolVar<T> const* VarR, FFVar* pVar1,
                          double const& Cst2)
{
  // Both operands constant
  if (pVar1->cst())
  {
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ,
            std::max(pVar1->num().val(), Cst2), *VarR, 1.);
    return;
  }

  it_Vars itVar1 = _Vars.find(pVar1->id());
  assert(itVar1 != _Vars.cend());

  // No relaxation
  if (options.ALLOW_NLIN.count(FFOp::MAXF))
  {
    add_cut(VarR->_var->opdef().first, *VarR, *itVar1->second, Cst2);
    return;
  }

  // Big-M values
  double const U = Op<T>::u(itVar1->second->_range), M1 = U - Cst2,
               M2 = Cst2 - Op<T>::l(itVar1->second->_range);

  // Special cases
  if (M1 <= 0)
  {
    // std::cout << "adding max cut M1<=0\n";
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, Cst2, *VarR, 1.);
    return;
  }
  if (M2 <= 0)
  {
    // std::cout << "adding max cut M2<=0\n";
    add_cut(VarR->_var->opdef().first, PolCut<T>::EQ, 0., *VarR, 1.,
            *itVar1->second, -1.);
    return;
  }

  // Check for any breakpoints in range
  bool bkpt_in_range = false;
  if (options.BREAKPOINT_TYPE != Options::NONE &&
      itVar1->second
              ->create_subdiv(Op<T>::l(itVar1->second->_range),
                              Op<T>::u(itVar1->second->_range))
              .size() > 2)
    bkpt_in_range = true;

  // Linear underestimator and piecewise-linear overestimator
  if (options.ALLOW_DISJ.count(FFOp::MAXF) || bkpt_in_range)
  {
    PolVar<T>* VarB = _append_aux(Op<T>::zeroone(), false);  // Auxiliary binary
    add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
            *itVar1->second, -1.);
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, M2, *VarR, 1.,
            *itVar1->second, -1., *VarB, M2);
    // Lower bound Cst2 implicitely enforced through range of VarR
    // add_cut( VarR->_var->opdef().first, PolCut<T>::GE, Cst2, *VarR, 1. );
    add_cut(VarR->_var->opdef().first, PolCut<T>::LE, Cst2, *VarR, 1., *VarB,
            -M1);
    return;
  }

  // Linear underestimator and overestimator
  // Lower bound Cst2 implicitely enforced through range of VarR
  // add_cut( VarR->_var->opdef().first, PolCut<T>::GE, Cst2, *VarR, 1. );
  add_cut(VarR->_var->opdef().first, PolCut<T>::GE, 0., *VarR, 1.,
          *itVar1->second, -1.);
  double const D = Op<T>::diam(itVar1->second->_range);
  add_cut(VarR->_var->opdef().first, PolCut<T>::LE, M2 * U, *VarR, D,
          *itVar1->second, -M1);
}

template <typename T>
inline bool
PolImg<T>::_add_LQ_MAXF(PolLQExpr<T>*& pLQ, const PolVar<T>* VarR, FFVar* pVar1,
                        FFVar* pVar2)
{
  if (pVar1->cst() && pVar2->cst())
  {
    if (!pLQ) pLQ = _append_LQ(VarR);
    pLQ->substitute(VarR, std::max(pVar1->num().val(), pVar2->num().val()));
    return true;
  }

  if (pVar1->cst())
  {
    auto itVar2 = _Vars.find(pVar2->id());
    if (pVar1->num().val() > Op<T>::u(itVar2->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, pVar1->num().val());
      return true;
    }
    else if (pVar1->num().val() < Op<T>::l(itVar2->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, 1., itVar2->second);
      return true;
    }
    return false;
  }

  if (pVar2->cst())
  {
    auto itVar1 = _Vars.find(pVar1->id());
    if (pVar2->num().val() > Op<T>::u(itVar1->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, pVar2->num().val());
      return true;
    }
    else if (pVar2->num().val() < Op<T>::l(itVar1->second->_range))
    {
      if (!pLQ) pLQ = _append_LQ(VarR);
      pLQ->substitute(VarR, 1., itVar1->second);
      return true;
    }
    return false;
  }

  auto itVar1 = _Vars.find(pVar1->id());
  auto itVar2 = _Vars.find(pVar2->id());
  if (Op<T>::l(itVar1->second->_range) > Op<T>::u(itVar2->second->_range))
  {
    if (!pLQ) pLQ = _append_LQ(VarR);
    pLQ->substitute(VarR, 1., itVar1->second);
    return true;
  }
  else if (Op<T>::u(itVar1->second->_range) < Op<T>::l(itVar2->second->_range))
  {
    if (!pLQ) pLQ = _append_LQ(VarR);
    pLQ->substitute(VarR, 1., itVar2->second);
    return true;
  }
  return false;
}

template <typename T>
inline void
PolImg<T>::_append_cuts_default(FFOp const* pOp, PolVar<T>* pPolVar)
{
  // CNST, VAR,
  // PLUS, SHIFT, NEG, MINUS, TIMES, SCALE, DIV, INV,
  // PROD, IPOW, DPOW, CHEB, SQR, SQRT, EXP, LOG, XLOG,
  // SIN, COS, TAN, ASIN, ACOS, ATAN, COSH, SINH, TANH,
  // FABS, ERF, FSTEP, MINF, MAXF, INTER

  switch (pOp->type)
  {
    case FFOp::CNST:
    case FFOp::VAR:
      break;

    case FFOp::SHIFT:
    case FFOp::PLUS:
      _add_cuts_PLUS(pPolVar, pOp->varin[0], pOp->varin[1]);
      break;

    case FFOp::MINUS:
      _add_cuts_MINUS(pPolVar, pOp->varin[0], pOp->varin[1]);
      break;

    case FFOp::NEG:
      _add_cuts_NEG(pPolVar, pOp->varin[0]);
      break;

    case FFOp::SCALE:
    case FFOp::TIMES:
      _add_cuts_TIMES(pPolVar, pOp->varin[0], pOp->varin[1]);
      break;

    case FFOp::INV:
    case FFOp::DIV:
      _add_cuts_DIV(pPolVar, pOp->varin[0], pOp->varin[1]);
      break;

    case FFOp::IPOW:
      _add_cuts_IPOW(pPolVar, pOp->varin[0], pOp->varin[1]->num().n);
      break;

    case FFOp::DPOW:
      _add_cuts_DPOW(pPolVar, pOp->varin[0], pOp->varin[1]->num().x);
      break;

    case FFOp::CHEB:
      _add_cuts_CHEB(pPolVar, pOp->varin[0], pOp->varin[1]->num().n);
      break;

    case FFOp::PROD:
      _add_cuts_PROD(pPolVar, pOp->varin);
      break;

    case FFOp::SQR:
      _add_cuts_SQR(pPolVar, pOp->varin[0]);
      break;

    case FFOp::SQRT:
      _add_cuts_SQRT(pPolVar, pOp->varin[0]);
      break;

    case FFOp::EXP:
      _add_cuts_EXP(pPolVar, pOp->varin[0]);
      break;

    case FFOp::LOG:
      _add_cuts_LOG(pPolVar, pOp->varin[0]);
      break;

    case FFOp::XLOG:
      _add_cuts_XLOG(pPolVar, pOp->varin[0]);
      break;

    case FFOp::FABS:
      _add_cuts_FABS(pPolVar, pOp->varin[0]);
      break;

    case FFOp::ERF:
      _add_cuts_ERF(pPolVar, pOp->varin[0]);
      break;

    case FFOp::FSTEP:
      _add_cuts_FSTEP(pPolVar, pOp->varin[0]);
      break;

    case FFOp::COS:
      _add_cuts_COS(pPolVar, pOp->varin[0]);
      break;

    case FFOp::SIN:
      _add_cuts_SIN(pPolVar, pOp->varin[0]);
      break;

    case FFOp::TAN:
      _add_cuts_TAN(pPolVar, pOp->varin[0]);
      break;

    case FFOp::ACOS:
      _add_cuts_ACOS(pPolVar, pOp->varin[0]);
      break;

    case FFOp::ASIN:
      _add_cuts_ASIN(pPolVar, pOp->varin[0]);
      break;

    case FFOp::ATAN:
      _add_cuts_ATAN(pPolVar, pOp->varin[0]);
      break;

    case FFOp::COSH:
      _add_cuts_COSH(pPolVar, pOp->varin[0]);
      break;

    case FFOp::SINH:
      _add_cuts_SINH(pPolVar, pOp->varin[0]);
      break;

    case FFOp::TANH:
      _add_cuts_TANH(pPolVar, pOp->varin[0]);
      break;

    case FFOp::INTER:
      _add_cuts_INTER(pPolVar, pOp->varin[0], pOp->varin[1]);
      break;

    case FFOp::MINF:
      _add_cuts_MINF(pPolVar, pOp->varin[0], pOp->varin[1]);
      break;

    case FFOp::MAXF:
      _add_cuts_MAXF(pPolVar, pOp->varin[0], pOp->varin[1]);
      break;

    default:
      std::cout << "  -> EXCEPTION FOR " << pPolVar->var() << ": " << *pOp
                << std::endl;
      throw Exceptions(Exceptions::INTERNAL);
  }
}

template <typename T>
inline void
PolImg<T>::_append_cuts_external(FFOp const* pOp, PolVar<T>* pPolVar)
{
  if (!pOp || pOp->type < FFOp::EXTERN) throw Exceptions(Exceptions::INTERNAL);

  size_t const nin  = pOp->varin.size();
  size_t const nout = pOp->varout.size();

  std::vector<PolVar<T>> vPolIn;
  vPolIn.reserve(nin);
  bool hascst = false;
  for (auto const& pvar : pOp->varin)
  {
    auto itvar = _Vars.find(pvar->id());
    // A constant operand has no polyhedral variable: pass its value, folded
    // into the right-hand sides of the cuts below
    if (itvar == _Vars.end())
    {
      if (!pvar->cst()) throw Exceptions(Exceptions::INTERNAL);
      vPolIn.push_back(PolVar<T>(pvar->num().val()));
      hascst = true;
      continue;
    }
#ifdef MC__POLIMG_DEBUG_EXTERNAL
    std::cout << std::endl << "varin: " << **itvar << std::endl;
#endif
    vPolIn.push_back(*(itvar->second));
  }

  // Scalar-valued operation
  if (nout == 1)
  {
    pOp->reval(typeid(PolVar<T>), 1, pPolVar, nin, vPolIn.data());
  }
  // Vector-valued operation
  else
  {
    std::vector<PolVar<T>> vPolOut;
    vPolOut.reserve(nout);
    for (auto const& pvar : pOp->varout)
    {
      auto itvar = _Vars.find(pvar->id());
#ifdef MC__POLIMG_CHECK
      if (itvar == _Vars.end()) throw Exceptions(Exceptions::INTERNAL);
#endif
#ifdef MC__POLIMG_DEBUG_EXTERNAL
      std::cout << std::endl << "varout: " << **itvar << std::endl;
#endif
      vPolOut.push_back(*(itvar->second));
      // Change _hascuts flags to true for *ALL* dependents to same cuts to be
      // appended multiple times
      itvar->second->set_cuts();
    }
    pOp->reval(typeid(PolVar<T>), nout, vPolOut.data(), nin, vPolIn.data());
  }

  // Fold the constant operands in the cuts of the operation
  if (!hascst) return;
  for (auto pCut : _Cuts)
    if (pCut->op() == pOp) pCut->fold();
}

template <typename T>
inline bool
PolImg<T>::_propagate_aggreg(PolLQExpr<T>*& pLQ, FFOp const* pOp,
                             PolVar<T>* pPolVar)
{
#ifdef MC__POLIMG_DEBUG_CUTS
  std::cout << "  -> LINEAR CUTS FOR " << _var << ": " << *pOp << std::endl;
#endif

  switch (pOp->type)
  {
    case FFOp::SHIFT:
    case FFOp::PLUS:
      if (!_add_LQ_PLUS(pLQ, pPolVar, pOp->varin[0], pOp->varin[1]))
        return false;
      break;

    case FFOp::MINUS:
      if (!_add_LQ_MINUS(pLQ, pPolVar, pOp->varin[0], pOp->varin[1]))
        return false;
      break;

    case FFOp::NEG:
      if (!_add_LQ_NEG(pLQ, pPolVar, pOp->varin[0])) return false;
      break;

    case FFOp::SCALE:
    case FFOp::TIMES:
      if (!_add_LQ_TIMES(pLQ, pPolVar, pOp->varin[0], pOp->varin[1]))
        return false;
      break;

    case FFOp::INV:
    case FFOp::DIV:
      if (!_add_LQ_DIV(pLQ, pPolVar, pOp->varin[0], pOp->varin[1]))
        return false;
      break;

    case FFOp::SQR:
      if (!_add_LQ_SQR(pLQ, pPolVar, pOp->varin[0])) return false;
      break;

    case FFOp::FABS:
      if (!_add_LQ_FABS(pLQ, pPolVar, pOp->varin[0])) return false;
      break;

    case FFOp::FSTEP:
      if (!_add_LQ_FSTEP(pLQ, pPolVar, pOp->varin[0])) return false;
      break;

    case FFOp::MINF:
      if (!_add_LQ_MINF(pLQ, pPolVar, pOp->varin[0], pOp->varin[1]))
        return false;
      break;

    case FFOp::MAXF:
      if (!_add_LQ_MAXF(pLQ, pPolVar, pOp->varin[0], pOp->varin[1]))
        return false;
      break;

    // INTER?
    default:
      return false;
  }

  for (auto const& Varin : pOp->varin)
  {
    auto itVarin = _Vars.find(Varin->id());
    if (itVarin == _Vars.end()) continue;
    _propagate_aggreg(pLQ, itVarin->second->var().opdef().first,
                      itVarin->second);
  }
  return true;
}

template <typename T>
inline void
PolImg<T>::_propagate_cuts(FFOp const* pOp, PolVar<T>* pPolVar)
{
  if (pPolVar->has_cuts()) return;

  pPolVar->set_cuts();
#ifdef MC__POLIMG_DEBUG_CUTS
  std::cout << "CUTS FOR " << pPolVar->name() << " (DAG: " << pPolVar->var()
            << ")" << ": " << *pOp << std::endl;
#endif

  // Nothing to do if underlying dag variable is constant
  if (!pOp)
  {
    if (!pPolVar->var().cst()) throw Exceptions(Exceptions::INTERNAL);
    // assert( pPolVar->var()->cst() );
    return;
  }

  // Regular operation
  if (pOp->type < FFOp::EXTERN)
  {
    PolLQExpr<T>* pLQ = nullptr;
    if (options.AGGREG_LQ && _propagate_aggreg(pLQ, pOp, pPolVar))
    {
      auto itCut = add_cut(pOp, PolCut<T>::EQ, -pLQ->cst(), *pPolVar, -1.);
      (*itCut)->append(pLQ->size(), pLQ->var(), pLQ->coef());
      (*itCut)->append(pLQ->qsize(), pLQ->qvar1(), pLQ->qvar2(), pLQ->qcoef());

      PolVar<T> const* pVarin = pLQ->var();
      for (unsigned i = 0; i < pLQ->size(); i++)
      {
        auto itVarin = _Vars.find(pVarin[i].var().id());
        if (itVarin == _Vars.end()) continue;
        _propagate_cuts(itVarin->second->var().opdef().first, itVarin->second);
      }

      PolVar<T> const* pqVar1 = pLQ->qvar1();
      PolVar<T> const* pqVar2 = pLQ->qvar2();
      for (unsigned i = 0; i < pLQ->qsize(); i++)
      {
        auto itqVar1 = _Vars.find(pqVar1[i].var().id());
        if (itqVar1 != _Vars.end())
          _propagate_cuts(itqVar1->second->var().opdef().first,
                          itqVar1->second);
        auto itqVar2 = _Vars.find(pqVar2[i].var().id());
        if (itqVar2 != _Vars.end())
          _propagate_cuts(itqVar2->second->var().opdef().first,
                          itqVar2->second);
      }
    }

    else
    {
      _append_cuts_default(pOp, pPolVar);
      for (auto const& pVarin : pOp->varin)
      {
        auto itVarin = _Vars.find(pVarin->id());
        if (itVarin == _Vars.end()) continue;
        _propagate_cuts(itVarin->second->var().opdef().first, itVarin->second);
      }
    }
  }

  // External operation
  else
  {
    // For vector operations, this also set _hascuts to true for other
    // dependents
    _append_cuts_external(pOp, pPolVar);
    for (auto const& pVarin : pOp->varin)
    {
      auto itVarin = _Vars.find(pVarin->id());
      if (itVarin == _Vars.end()) continue;
      _propagate_cuts(itVarin->second->var().opdef().first, itVarin->second);
    }
  }
}

template <typename T>
inline void
PolImg<T>::generate_cuts(std::vector<PolVar<T>> const& vdep, bool const reset)
{
  // std::cerr << "options.ALLOW_NLIN.size() = " << options.ALLOW_NLIN.size() <<
  // std::endl;
  generate_cuts(vdep.size(), vdep.data(), reset);
}

template <typename T>
inline void
PolImg<T>::generate_cuts(unsigned const ndep, PolVar<T> const* pdep,
                         bool const reset)
{
  // Reset cuts in polyhedral image?
  if (reset) reset_cuts();
  _erase_LQ();

  // Propagate cuts through all dependent subtrees; a dependent without DAG
  // variable -- a constant, e.g. a function that does not depend on the
  // variables, or an auxiliary variable -- has none
  for (unsigned i = 0; i < ndep; i++)
  {
    if (!pdep[i]._var) continue;
    auto itDep = _Vars.find(pdep[i].var().id());
    if (itDep == _Vars.end()) continue;
    _propagate_cuts(itDep->second->var().opdef().first, itDep->second);
  }
}

template <typename T>
inline void
PolImg<T>::generate_cuts(std::set<unsigned> const& ndxdep,
                         std::vector<PolVar<T>> const& vdep, bool const reset)
{
  // Reset cuts in polyhedral image?
  if (reset) reset_cuts();
  _erase_LQ();

  // Propagate cuts through all dependent subtrees
  for (auto const& i : ndxdep)
  {
    assert(i < vdep.size());
    if (!vdep[i]._var) continue;  // constant or auxiliary dependent: no subtree
    auto itDep = _Vars.find(vdep[i].var().id());
    if (itDep == _Vars.end()) continue;
    _propagate_cuts(itDep->second->var().opdef().first, itDep->second);
  }
}

template <typename T>
template <typename KEY, typename COMP>
inline void
PolImg<T>::generate_cuts(std::map<KEY, PolVar<T>, COMP> const& mdep,
                         const bool reset)
{
  // Reset cuts in polyhedral image?
  if (reset) reset_cuts();
  _erase_LQ();

  // Propagate cuts through all dependent subtrees
  for (auto const& [dum, dep] : mdep)
  {
    if (!dep._var) continue;  // constant or auxiliary dependent: no subtree
    auto itDep = _Vars.find(dep.var().id());
    if (itDep == _Vars.end()) continue;
    _propagate_cuts(itDep->second->var().opdef().first, itDep->second);
  }
}

}  // namespace mc

// #include "mcop.hpp"

namespace mc
{

//! @brief Specialization of the mc::Op templated structure for use of type
//! mc::PolVar as template type in other MC++ classes
template <typename T>
struct Op<mc::PolVar<T>>
{
  typedef mc::PolVar<T> PV;
  static PV
  point(const double c)
  {
    return PV(c);
  }
  static PV
  zeroone()
  {
    throw std::runtime_error("operation not permitted");
  }  // { return PV( mc::Op<T>::zeroone() ); }
  static void
  I(PV& x, const PV& y)
  {
    x = y;
  }
  static double
  l(const PV& x)
  {
    return mc::Op<T>::l(x.range());
  }
  static double
  u(const PV& x)
  {
    return mc::Op<T>::u(x.range());
  }
  static double
  abs(const PV& x)
  {
    return mc::Op<T>::abs(x.range());
  }
  static double
  mid(const PV& x)
  {
    return mc::Op<T>::mid(x.range());
  }
  static double
  diam(const PV& x)
  {
    return mc::Op<T>::diam(x.range());
  }
  static PV
  inv(const PV& x)
  {
    return mc::inv(x);
  }
  static PV
  sqr(const PV& x)
  {
    return mc::sqr(x);
  }
  static PV
  sqrt(const PV& x)
  {
    return mc::sqrt(x);
  }
  static PV
  log(const PV& x)
  {
    return mc::log(x);
  }
  static PV
  xlog(const PV& x)
  {
    return mc::xlog(x);
  }
  static PV
  lmtd(const PV& x, const PV& y)
  {
    throw std::runtime_error("operation not permitted");
  }
  //  { return mc::lmtd(x,y); }
  static PV
  rlmtd(const PV& x, const PV& y)
  {
    throw std::runtime_error("operation not permitted");
  }
  //  { return mc::rlmtd(x,y); }
  static PV
  fabs(const PV& x)
  {
    return mc::fabs(x);
  }
  static PV
  exp(const PV& x)
  {
    return mc::exp(x);
  }
  static PV
  cos(const PV& x)
  {
    return mc::cos(x);
  }
  static PV
  sin(const PV& x)
  {
    return mc::sin(x);
  }
  static PV
  tan(const PV& x)
  {
    return mc::tan(x);
  }
  static PV
  acos(const PV& x)
  {
    return mc::acos(x);
  }
  static PV
  asin(const PV& x)
  {
    return mc::asin(x);
  }
  static PV
  atan(const PV& x)
  {
    return mc::atan(x);
  }
  static PV
  cosh(const PV& x)
  {
    return mc::cosh(x);
  }
  static PV
  sinh(const PV& x)
  {
    return mc::sinh(x);
  }
  static PV
  tanh(const PV& x)
  {
    return mc::tanh(x);
  }
  static PV
  erf(const PV& x)
  {
    return mc::erf(x);
  }
  static PV
  erfc(const PV& x)
  {
    return 1 - mc::erf(x);
  }
  static PV
  fstep(const PV& x)
  {
    return mc::fstep(x);
  }
  static PV
  bstep(const PV& x)
  {
    return mc::fstep(-x);
  }
  static PV
  min(const PV& x, const PV& y)
  {
    return mc::min(x, y);
  }
  static PV
  max(const PV& x, const PV& y)
  {
    return mc::max(x, y);
  }
  template <typename EXP>
  static PV
  pow(const PV& x, const EXP& y)
  {
    return mc::pow(x, y);
  }
  static PV
  cheb(const PV& x, const unsigned n)
  {
    return mc::cheb(x, n);
  }
  static PV
  prod(const unsigned int n, const PV* x)
  {
    return mc::prod(n, x);
  }
  static PV
  monom(const unsigned int n, const PV* x, const unsigned* k)
  {
    throw std::runtime_error("operation not permitted");
  }
  //  { return mc::monom(n,x,k); }
  static PV
  hull(const PV& x, const PV& y)
  {
    return mc::Op<T>::hull(x.range(), y.range());
  }
  static bool
  inter(PV& xIy, const PV& x, const PV& y)
  {
    try
    {
      xIy = x ^ y;
      return true;
    }
    catch (typename mc::PolImg<T>::Exceptions& eObj)
    {
      return false;
    }
  }
  static bool
  eq(const PV& x, const PV& y)
  {
    return mc::Op<T>::eq(x.range(), y.range());
  }
  static bool
  ne(const PV& x, const PV& y)
  {
    return mc::Op<T>::ne(x.range(), y.range());
  }
  static bool
  lt(const PV& x, const PV& y)
  {
    return mc::Op<T>::lt(x.range(), y.range());
  }
  static bool
  le(const PV& x, const PV& y)
  {
    return mc::Op<T>::le(x.range(), y.range());
  }
  static bool
  gt(const PV& x, const PV& y)
  {
    return mc::Op<T>::gt(x.range(), y.range());
  }
  static bool
  ge(const PV& x, const PV& y)
  {
    return mc::Op<T>::ge(x.range(), y.range());
  }
};

}  // namespace mc

#endif
