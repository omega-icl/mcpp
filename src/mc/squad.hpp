// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

/*!
\page page_SQUAD Decomposition of Sparse Polynomials into Quadratic Forms
\author Benoit Chachuat
\version 5
\date 2026

The class mc::SQuad defined in <tt>squad.hpp</tt> enables the reformulation of sparse multivariate polynomials into a set of quadratic forms via the introduction of auxiliary variables [<A href="https://doi.org/10.1007/BF01070233">Shor, 1987</A>; <A href="https://doi.org/10.1080/00986449208936033">Manousiouthakis & Sourlas, 1992</A>; <A href="http://www.biomedcentral.com/1752-0509/4/69">Rumschinski <i>et al.</i>, 2010</A>]

\section sec_SQUAD_algo What is the Algorithm Running Behind the Reformulation?

Consider the following sparse multivariate polynomials:
\f{align*}
p_i(\mathbf{x}) :=\ & \sum_{j=1}^{J_i} a_{i,j} m_{i,j}(\mathbf{x}),\ \ i=1,\ldots, I\\
\text{with}\ m_{i,j}(\mathbf{x}) :=\ & x_1^{\alpha_{i,j,1}}\cdots x_{n_x}^{\alpha_{i,j,n_x}},\ \ j = 1,\ldots,J_i
\f}
with coefficients \f$a_{i,j} \in \mathbb{R}\f$ and exponents \f$\alpha_{i,j,k}\in\mathbb{Z}^+\f$. The reformulation entails the construction of a list \f$\Xi\f$ of monomials in the variables \f$\mathbf{x}\f$, with the following properties [<A href="http://www.biomedcentral.com/1752-0509/4/69">Rumschinski <i>et al.</i>, 2010</A>]:
-# For every monomial \f$m\f$ in any polynomial function \f$p_i\f$, there exists \f$\xi_1, \xi_2 \in \Xi\f$ such that \f$m = \xi_1\cdot \xi_2\f$
-# For every monomial \f$m \in \Xi\f$ of degree higher than 1, there exists \f$\xi_1, \xi_2 \in \Xi\f$ such that \f$m = \xi_1\cdot \xi_2\f$
-# The constant monomial \f$1 \in \Xi\f$

From Property 1, any polynomial function \f$p_i\f$ can be rewritten into quadratic form as:
\f{align*}
p_i(\mathbf{x},\mathbf{y}) =\ & \boldsymbol{\xi}^\intercal \mathbf{Q}_i \boldsymbol{\xi},\ i = 0,\ldots,n_{\rm t} \label{eq:mainqf}
\f}
where the variable vectors \f$\boldsymbol{\xi}\f$ correspond to the elements of the list \f$\Xi\f$; and \f$\mathbf{Q}_i\in\mathbb{S}_+^{n_\xi}\f$ are suitable real symmetric matrices with \f$n_\xi=|\Xi|\f$.

From Property 2, decomposing the elements in \f$\Xi\f$ with degree higher than 1 into products of lower-order monomials also in \f$\Xi\f$ gives rise to auxiliary quadratic constraints:
\f{align*}
\boldsymbol{\xi}^\intercal \mathbf{A}_i \boldsymbol{\xi} = 0,\ i = 0,\ldots,n_{\rm a} \label{eq:auxqf}
\f}
for suitable real symmetric matrices \f$\mathbf{A}_i\in\mathbb{S}_+^{n_\xi}\f$.

<CENTER><TABLE BORDER=0>
<TR>
<TD>\image html Quadratization_algo.png width=35%</TD>
</TR>
</TABLE></CENTER>

The decomposition procedure implemented in mc::SQuad consists of the recursive application of Algorithm 1 to each monomial term \f$m\f$ in any polynomial functions \f$p_i\f$, starting with \f$1\f$ and any participating variables as the list \f$\Xi\f$. The monomials are processed either in increasing or decreasing order, using the <A href="https://en.wikipedia.org/wiki/Monomial_order#Graded_lexicographic_order">graded lexicographic order</a> (grlex) of monomials by default. The function <TT>Decompose</TT> proceeds by decomposing a monomial \f$m\f$ into the monomial product \f$\xi_1\cdot\xi_2\f$, and keeps processing the monomial factors \f$\xi_1\f$ and \f$\xi_2\f$ until they or their own factors are all found in the monomial set \f$\Xi\f$. The latter set is grown dynamically in the function <TT>SubExpression</TT> by appending any factor \f$\xi_1\f$ or \f$\xi_2\f$ not initially present (line 22), and so is the set \f$\Gamma\f$ of auxiliary quadratic constraints (line 21) so the quadratization is exact.

Optionally, extra quadratic equality constraints may be generated between each newly inserted monomials and other monomials in \f$\Xi\f$ (lines 23-24). These constraints arise due to multiple possible decompositions of higher-order monomials in terms of existing factors in \f$\Xi\f$ and are structurally redundant in the sense that the quadratization remains exact without them. Such redundant constraints may strengthen a QCP relaxation of a polynomial optimization program since they do not add extra auxiliary variables [<A href="https://doi.org/10.1007/s10898-006-9005-4">Liberti & Pantelides, 2006</A>; <A href="https://doi.org/10.1016/j.compchemeng.2011.01.035">Ruiz & Grossmann, 2011</A>]. However, they introduce new bilinear or square terms in the QCP relaxation which reduce its sparsity as a result.

Algorithm 1 starts by testing if \f$m\f$ can be decomposed in terms of monomials that are already present in \f$\Xi\f$ (line 2), in an attempt to reducing the number of auxiliary variables and constraints in the reformulation. Several such decompositions may be possible, in which case preference is given to the trivial decomposition \f$1\cdot m\f$ if \f$m\in\Xi\f$; otherwise, a decomposition \f$\xi_1\cdot\xi_2=m\f$ is chosen whereby \f$\xi_1\f$ and \f$\xi_2\f$ are as close as possible in the grlex order. Failing this, the algorithm tests if part of \f$m\f$ comprise an existing monomial \f$\xi_1\in\Xi\f$ with total degree greater than one, with ties broken in favor of larger monomial in grlex order (line 4). The other factor \f$\xi_2\f$ is further decomposed, as necessary (line 5). If no such decompositions are possible for the current list \f$\Xi\f$ yet \f$m\f$ is multilinear (line 6), a decomposition is chosen whereby \f$\xi_1\f$ and \f$\xi_2\f$ are as close as possible in the grlex sense (line 7), then both \f$\xi_1\f$ and \f$\xi_2\f$ are further processed. In case \f$m\f$ is not multilinear but contains one or more variables with odd degree (line 10), it is split into a multilinear term &mdash; which is further processed as earlier &mdash; and a monomial where all the variable degrees are even (line 11). This latter type of monomials are simply processed as square terms (line 15).


\section sec_SQUAD_process How Do I Reformulate a (Set of) Sparse Polynomial Model(s)?

For illustration, consider the problem to quadratize the following polynomials:
\f{align*}
  p_0(x_0,x_1,x_2) :=\ & \left(x_0+x_1^2-2 x_2\right)^3\\
  p_1(x_1) :=\ & 2 x_1^2-1
\f}

It is convenient to leverage MC++'s sparse polynomial class in <A>spoly.hpp</a>
\code
      #include "spoly.hpp"
\endcode
to help construct the polynomials in the desired format:
\code
      unsigned const NX = 3, NP = 2;
      mc::SPoly<> X[NX], P[NP];
      for( unsigned i=0; i<NX; i++ ) X[i].var( i );
      P[0] = pow( X[0] + sqr( X[1] ) - 2 * X[2], 3 );
      P[1] = 2 * sqr( X[1] ) - 1;

      std::cout << "\nSparse multivariate polynomials:";
      for( unsigned i=0; i<NP; i++ )
        std::cout << P[i];
\endcode
The last three line display the resulting sparse polynomial expressions, here adopting a monomial basis representation:
\verbatim
    Sparse multivariate polynomials:

     1.0000000e+00   3  [0]^3
    -6.0000000e+00   3  [0]^2·[2]
     1.2000000e+01   3  [0]·[2]^2
    -8.0000000e+00   3  [2]^3
     3.0000000e+00   4  [0]^2·[1]^2
    -1.2000000e+01   4  [0]·[1]^2·[2]
     1.2000000e+01   4  [1]^2·[2]^2
     3.0000000e+00   5  [0]·[1]^4
    -6.0000000e+00   5  [1]^4·[2]
     1.0000000e+00   6  [1]^6
       R     =  [ 0.0000000e+00, 0.0000000e+00]
       B     =  [-2.7000000e+01, 6.4000000e+01]
       I     =  { 0 1 2 }

    -1.0000000e+00   0  1
     2.0000000e+00   2  [1]^2
       R     =  [ 0.0000000e+00, 0.0000000e+00]
       B     =  [-1.0000000e+00, 1.0000000e+00]
       I     =  { 1 }
\endverbatim

The quadratization requires the header file <tt>squad.hpp</tt> to be included:
\code
      #include "squad.hpp"
\endcode
An environment <a>mc::SQuad</a> is defined and the sparse multivariate polynomials are quadratized by calling the method <a>mc::SQuad::process</a> for each sparse polynomial. This method takes a coefficient map (or an array of maps) as argument, which is of type <a>std::map<mc::SMon,double,mc::lt_SMon></a> where the class mc::SMon is used to store and manipulate sparse monomials and mc::lt_SMon implements the grlex order:
\code
      mc::SQuad<> SQF;
      SQF.process( NP, P, &mc::SPoly<>::mapmon );
      std::cout << "\nSparse quadratic forms:\n" << SQF;
\endcode
By default, the quadratization expects polynomials in monomial basis, the monomials are processed in decreased grlex order, and no redundant constraints are appended (see \ref sec_SQUAD_opt). The final line displays the equivalent quadratic forms:
\verbatim
Sparse quadratic forms:

  12 Monomials: [ 1 [0] [1] [2] [0]^2 [0]·[1] [0]·[2] [1]^2 [1]·[2] [2]^2 [1]^3 [1]^4 ]

  Quadratic form for P[0]:
    1.00000e+00    ( [0] ; [0]^2 )
   -6.00000e+00    ( [0] ; [0]·[2] )
    1.20000e+01    ( [0] ; [2]^2 )
    3.00000e+00    ( [0] ; [1]^4 )
   -8.00000e+00    ( [2] ; [2]^2 )
   -6.00000e+00    ( [2] ; [1]^4 )
    3.00000e+00    ( [0]·[1] ; [0]·[1] )
   -1.20000e+01    ( [0]·[2] ; [1]^2 )
    1.20000e+01    ( [1]·[2] ; [1]·[2] )
    1.00000e+00    ( [1]^3 ; [1]^3 )

  Quadratic form for P[1]:
   -1.00000e+00    ( 1 ; 1 )
    2.00000e+00    ( 1 ; [1]^2 )

  Auxiliary quadratic form #1:
   -1.00000e+00    ( 1 ; [1]^2 )
    1.00000e+00    ( [1] ; [1] )

  Auxiliary quadratic form #2:
   -1.00000e+00    ( 1 ; [1]^3 )
    1.00000e+00    ( [1] ; [1]^2 )

  Auxiliary quadratic form #3:
   -1.00000e+00    ( 1 ; [1]^4 )
    1.00000e+00    ( [1] ; [1]^3 )

  Auxiliary quadratic form #4:
   -1.00000e+00    ( 1 ; [1]·[2] )
    1.00000e+00    ( [1] ; [2] )

  Auxiliary quadratic form #5:
   -1.00000e+00    ( 1 ; [0]·[2] )
    1.00000e+00    ( [0] ; [2] )

  Auxiliary quadratic form #6:
   -1.00000e+00    ( 1 ; [0]·[1] )
    1.00000e+00    ( [0] ; [1] )

  Auxiliary quadratic form #7:
   -1.00000e+00    ( 1 ; [2]^2 )
    1.00000e+00    ( [2] ; [2] )

  Auxiliary quadratic form #8:
   -1.00000e+00    ( 1 ; [0]^2 )
    1.00000e+00    ( [0] ; [0] )
\endverbatim

These results show that a total of 12 monomials participate in the quadratic forms: The constant monomial \f$\xi_0=1\f$; the participating variables \f$\xi_1:=x_0\f$, \f$\xi_2:=x_1\f$, \f$\xi_3=x_2\f$; and 8 lifted monomials \f$x_4:=x_0^2\f$, \f$\xi_5:=x_0\cdot x_1\f$, \f$\xi_6:=x_0\cdot x_2\f$, \f$\xi_7:=x_1^2\f$, \f$\xi_8:=x_1\cdot x_2\f$, \f$\xi_9:=x_2^2\f$, \f$\xi_{10}:=x_1^3\f$, \f$\xi_{11}:=x_1^4\f$. A reformulation of the polynomials \f$p_0,p_1\f$ in terms of these monomials is given by:
\f{align*}
  q_0(\xi_0,\ldots,\xi_{11}) =\ & \xi_1\cdot \xi_4 - 6 \xi_1\cdot \xi_6 + 12 \xi_1\cdot \xi_9 + 3 \xi_1\cdot \xi_{11} - 8 \xi_3\cdot \xi_9 - 6 \xi_3\cdot \xi_{11} + 3 \xi_5^2 - 12 \xi_6\cdot \xi_7 + 12 \xi_8^2 + \xi_{10}^2\\
  q_1(\xi_0,\ldots,\xi_{11}) =\ & - \xi_0^2 + 2 \xi_0\cdot\xi_7
\f}
with the following 8 auxiliary quadratic constraints are also generated:
\f{align*}
  \xi_1^2 - \xi_0\cdot\xi_4 =\ & 0\\
  \xi_1\cdot\xi_2 - \xi_0\cdot\xi_5 =\ & 0\\
  \xi_1\cdot\xi_3 - \xi_0\cdot\xi_6 =\ & 0\\
  \xi_2^2 - \xi_0\cdot\xi_7 =\ & 0\\
  \xi_2\cdot\xi_3 - \xi_0\cdot\xi_8 =\ & 0\\
  \xi_3^2 - \xi_0\cdot\xi_9 =\ & 0\\
  \xi_2\cdot\xi_7 - \xi_0\cdot\xi_{10} =\ & 0\\
  \xi_2\cdot\xi_{10} - \xi_0\cdot\xi_{11} =\ & 0\\
\f}

With the redundant constraint option activated before the quadratization:
\code
      SQuad<> SQF;
      SQF.options.REDUC = true;
      SQF.process( NP, P, &mc::SPoly<>::mapmon );
      std::cout << "\nSparse quadratic forms:\n" << SQF;
\endcode
the final display changes to:
\verbatim
Sparse quadratic forms:

  12 Monomials: [ 1 [0] [1] [2] [0]^2 [0]·[1] [0]·[2] [1]^2 [1]·[2] [2]^2 [1]^3 [1]^4 ]

  Quadratic form for P[0]:
    1.00000e+00    ( [0] ; [0]^2 )
   -6.00000e+00    ( [0] ; [0]·[2] )
    1.20000e+01    ( [0] ; [2]^2 )
    3.00000e+00    ( [0] ; [1]^4 )
   -8.00000e+00    ( [2] ; [2]^2 )
   -6.00000e+00    ( [2] ; [1]^4 )
    3.00000e+00    ( [0]·[1] ; [0]·[1] )
   -1.20000e+01    ( [0]·[2] ; [1]^2 )
    1.20000e+01    ( [1]·[2] ; [1]·[2] )
    1.00000e+00    ( [1]^3 ; [1]^3 )

  Quadratic form for P[1]:
   -1.00000e+00    ( 1 ; 1 )
    2.00000e+00    ( 1 ; [1]^2 )

  Auxiliary quadratic form #1:
   -1.00000e+00    ( 1 ; [1]^2 )
    1.00000e+00    ( [1] ; [1] )

  Auxiliary quadratic form #2:
   -1.00000e+00    ( 1 ; [1]^3 )
    1.00000e+00    ( [1] ; [1]^2 )

  Auxiliary quadratic form #3:
   -1.00000e+00    ( [1] ; [1]^3 )
    1.00000e+00    ( [1]^2 ; [1]^2 )

  Auxiliary quadratic form #4:
   -1.00000e+00    ( 1 ; [1]^4 )
    1.00000e+00    ( [1] ; [1]^3 )

  Auxiliary quadratic form #5:
   -1.00000e+00    ( [1] ; [1]^4 )
    1.00000e+00    ( [1]^2 ; [1]^3 )

  Auxiliary quadratic form #6:
   -1.00000e+00    ( [1]^2 ; [1]^4 )
    1.00000e+00    ( [1]^3 ; [1]^3 )

  Auxiliary quadratic form #7:
   -1.00000e+00    ( 1 ; [1]·[2] )
    1.00000e+00    ( [1] ; [2] )

  Auxiliary quadratic form #8:
   -1.00000e+00    ( [1] ; [1]·[2] )
    1.00000e+00    ( [2] ; [1]^2 )

  Auxiliary quadratic form #9:
    1.00000e+00    ( [2] ; [1]^3 )
   -1.00000e+00    ( [1]^2 ; [1]·[2] )

  Auxiliary quadratic form #10:
    1.00000e+00    ( [2] ; [1]^4 )
   -1.00000e+00    ( [1]·[2] ; [1]^3 )

  Auxiliary quadratic form #11:
   -1.00000e+00    ( 1 ; [0]·[2] )
    1.00000e+00    ( [0] ; [2] )

  Auxiliary quadratic form #12:
    1.00000e+00    ( [0] ; [1]·[2] )
   -1.00000e+00    ( [1] ; [0]·[2] )

  Auxiliary quadratic form #13:
   -1.00000e+00    ( 1 ; [0]·[1] )
    1.00000e+00    ( [0] ; [1] )

  Auxiliary quadratic form #14:
    1.00000e+00    ( [0] ; [1]^2 )
   -1.00000e+00    ( [1] ; [0]·[1] )

  Auxiliary quadratic form #15:
    1.00000e+00    ( [1] ; [0]·[2] )
   -1.00000e+00    ( [2] ; [0]·[1] )

  Auxiliary quadratic form #16:
    1.00000e+00    ( [0] ; [1]·[2] )
   -1.00000e+00    ( [2] ; [0]·[1] )

  Auxiliary quadratic form #17:
    1.00000e+00    ( [0] ; [1]^3 )
   -1.00000e+00    ( [0]·[1] ; [1]^2 )

  Auxiliary quadratic form #18:
    1.00000e+00    ( [0] ; [1]^4 )
   -1.00000e+00    ( [0]·[1] ; [1]^3 )

  Auxiliary quadratic form #19:
   -1.00000e+00    ( 1 ; [2]^2 )
    1.00000e+00    ( [2] ; [2] )

  Auxiliary quadratic form #20:
   -1.00000e+00    ( [0] ; [2]^2 )
    1.00000e+00    ( [2] ; [0]·[2] )

  Auxiliary quadratic form #21:
   -1.00000e+00    ( [1] ; [2]^2 )
    1.00000e+00    ( [2] ; [1]·[2] )

  Auxiliary quadratic form #22:
   -1.00000e+00    ( [0]·[1] ; [2]^2 )
    1.00000e+00    ( [0]·[2] ; [1]·[2] )

  Auxiliary quadratic form #23:
   -1.00000e+00    ( [1]^2 ; [2]^2 )
    1.00000e+00    ( [1]·[2] ; [1]·[2] )

  Auxiliary quadratic form #24:
   -1.00000e+00    ( 1 ; [0]^2 )
    1.00000e+00    ( [0] ; [0] )

  Auxiliary quadratic form #25:
    1.00000e+00    ( [0] ; [0]·[1] )
   -1.00000e+00    ( [1] ; [0]^2 )

  Auxiliary quadratic form #26:
    1.00000e+00    ( [0] ; [0]·[2] )
   -1.00000e+00    ( [2] ; [0]^2 )
\endverbatim
The quadratization still introduces 12 monomials but 26 auxiliary quadratic constraints are now identified, including the following 18 redundant quadratic constraints:
\f{align*}
  \xi_7^2 - \xi_2\cdot\xi_{10} =\ & 0\\
  \xi_7\cdot\xi_{10} - \xi_2\cdot\xi_{11} =\ & 0\\
  \xi_{10}^2 - \xi_7\cdot\xi_{11} =\ & 0\\
  \xi_2\cdot\xi_8 - \xi_3\cdot\xi_7 =\ & 0\\
  \xi_3\cdot\xi_{10} - \xi_7\cdot\xi_8 =\ & 0\\
  \xi_3\cdot\xi_{11} - \xi_8\cdot\xi_{10} =\ & 0\\
  \xi_1\cdot\xi_8 - \xi_2\cdot\xi_6 =\ & 0\\
  \xi_1\cdot\xi_7 - \xi_2\cdot\xi_5 =\ & 0\\
  \xi_2\cdot\xi_6 - \xi_3\cdot\xi_5 =\ & 0\\
  \xi_1\cdot\xi_8 - \xi_3\cdot\xi_5 =\ & 0\\
  \xi_5\cdot\xi_7 - \xi_1\cdot\xi_{10} =\ & 0\\
  \xi_5\cdot\xi_{10} - \xi_1\cdot\xi_{11} =\ & 0\\
  \xi_3\cdot\xi_6 - \xi_1\cdot\xi_9 =\ & 0\\
  \xi_3\cdot\xi_8 - \xi_2\cdot\xi_9 =\ & 0\\
  \xi_6\cdot\xi_8 - \xi_5\cdot\xi_9 =\ & 0\\
  \xi_8^2 - \xi_7\cdot\xi_9 =\ & 0\\
  \xi_1\cdot\xi_5 - \xi_2\cdot\xi_4 =\ & 0\\
  \xi_1\cdot\xi_6 - \xi_3\cdot\xi_4 =\ & 0\\
\f}

The quadratization may also be performed in Chebyshev basis instead of the default monomial basis. And the monomials may be processed in increasing grlex order rather than the default decreasing grlex order.

Pointers of type mc::SMon to the monomials participating in the quadratic forms can be retrieved with the method mc::SQuad::SetMon, which is of type std::set<SMon const*,lt_pSMon>.

The sparse coefficient matrices defining the main quadratic forms for each processed multivariate polynomial and the corresponding auxiliary quadratic constraints can be retrieved with the methods mc::SQuad::MatFct and mc::SQuad::MatRed, respectively. These coefficient matrices are of the type std::map<std::pair<SMon const*,SMon const*>,double,lt_SQuad> where the comparison operator mc::lt_SQuad orders monomial pairs in grlex order for both elements.


\section sec_SQUAD_param How Do I Reformulate Polynomials whose Coefficients Depend on Parameters?

Some of the variables of the polynomials may be declared as <b>parameters</b> with the method mc::SQuad::set_parameter, before the polynomials are processed. Parameters are treated like coefficients: they do not take part in the monomials of the quadratic forms and never give rise to an auxiliary variable, so that the reformulation is the same whatever their values. A polynomial is first written as
\f{align*}
  p_i({\bf x},{\bf q}) = \sum_k m_k({\bf q})\cdot g_{i,k}({\bf x})
\f}
with \f$m_k({\bf q})\f$ the distinct monomials in the parameters \f${\bf q}\f$ found in its terms (the constant monomial 1 for the terms without parameter) and \f$g_{i,k}\f$ polynomials in the other variables with numerical coefficients. Each \f$g_{i,k}\f$ is given its own quadratic form \f$\boldsymbol{\xi}^{\sf T}{\bf Q}_{i,k}\boldsymbol{\xi}\f$ in mc::SQuad::MatFct, so that
\f{align*}
  p_i({\bf x},{\bf q}) = \sum_k m_k({\bf q})\cdot \boldsymbol{\xi}^{\sf T}{\bf Q}_{i,k}\,\boldsymbol{\xi}
\f}
The method mc::SQuad::ParFct returns, for each quadratic form in mc::SQuad::MatFct and in the same order, the position \f$i\f$ of its polynomial among those processed and the parameter monomial \f$m_k\f$ that multiplies it, expressed in the basis of the polynomials passed to mc::SQuad::process. The quadratic forms of a polynomial are consecutive, in increasing order of their parameter monomials. For instance:

\code
      mc::SQuad<> SQF;
      SQF.set_parameter( { 2 } );                       // variable 2 is a parameter
      SQF.process( NP, P, &mc::SPoly<>::mapmon );
      for( unsigned k=0; k<SQF.MatFct().size(); ++k ){
        auto const& [ipol,parmon] = SQF.ParFct()[k];    // polynomial P[ipol], multiplied by parmon
        auto const& mat = SQF.MatFct()[k];
        ...
      }
\endcode

Without parameters, each polynomial has a single quadratic form, multiplied by the constant monomial: the positions in mc::SQuad::MatFct are those of the polynomials. The parameters are kept by mc::SQuad::reset.


\section sec_SQUAD_optim How do I minimize the number of auxiliary variables in my reformulation?

The decomposition of mc::SQuad is a heuristic. A decomposition with the least number of auxiliary variables can be sought with mixed-integer programming: this is done by the class mc::SQuadOpt of CANON, which derives from mc::SQuad and adds a member <tt>optimize</tt> and the options of its solver. mc::SQuad itself needs no solver.


\section sec_SQUAD_opt What are the options in mc::SQuad and how do I set them?

The public member mc::SQuad::options of an object can be used to set/modify its options; e.g.,

\code
      mc::SQuad<> SQF;
      SQF.options.BASIS = mc::SQuad<>::Options::CHEB;
      SQF.options.ORDER = mc::SQuad<>::Options::DEC;
\endcode

The options belong to the object and are copied with it, so that objects with different options
can be used side by side, including in different threads. In an object of a class derived from
mc::SQuad with options of its own, mc::SQuad::options refers to those.

The available options are the following:

<TABLE border="1">
 <TR><TH><b>Name</b>  <TD><b>Type</b> <TD><b>Default</b> <TD><b>Description</b>
 <TR><TD><tt>mc::SQuad::Options::BASIS</tt> <TD><tt>int</tt> <TD>mc::SQuad::Options::MONOM <TD>Basis representation of the multivariate polynomial - mc::SQuad::Options::MONOM: monomial basis, mc::SQuad::Options::CHEB: Chebyshev basis
 <TR><TD><tt>mc::SQuad::Options::ORDER</tt> <TD><tt>int</tt> <TD>mc::SQuad::Options::DEC <TD>Processing order for the monomial terms - mc::SQuad::Options::INC: increasing grlex monomial order, mc::SQuad::Options::DEC: decreasing grlex monomial order
 <TR><TD><tt>mc::SQuad::Options::PREPROC</tt> <TD><tt>bool</tt> <TD>true <TD>Whether to preprocess the search by identifying bottleneck monomials
 <TR><TD><tt>mc::SQuad::Options::REDUC</tt> <TD><tt>bool</tt> <TD>false <TD>Whether to search for and append extra reduction constraints
 <TR><TD><tt>mc::SQuad::Options::CHKTOL</tt> <TD><tt>double</tt> <TD>1e-10 <TD>Tolerance for checking exactness of quadratic forms
 <TR><TD><tt>mc::SQuad::Options::DISPLEN</tt> <TD><tt>unsigned int</tt> <TD>5 <TD>Number of digits in output stream
</TABLE>


\section sec_SQUAD_err What Errors Can Be Encountered during the Quadratization of a Multivariate Polynomial?

Errors are managed based on the exception handling mechanism of the C++ language. Each time an error is encountered, a class object of type mc::SQuad::Exceptions is thrown, which contains the type of error. It is the user's responsibility to test whether an exception was thrown during a quadratization, and then make the appropriate changes. Should an exception be thrown and not caught, the program will stop.

Possible errors encountered during quadratization of a multivariate polynomial are:

<TABLE border="1">
 <TR><TH><b>Number</b> <TD><b>Description</b>
 <TR><TH><tt>-33</tt> <TD>Internal error
</TABLE>

\section sec_SQUAD_refs References

- L Liberti, CC Pantelides, <A href="https://doi.org/10.1007/s10898-006-9005-4">An exact reformulation algorithm for large nonconvex NLPs involving bilinear terms</A>, <I>Journal of Global Optimization</I> <B>36</B>:161–189, 2006
- V Manousiouthakis, D Sourlas, <A href="https://doi.org/10.1080/00986449208936033">A global optimization approach to rationally constrained rational programming</A>, <I>Chemical Engineering Communications</I> <B>115</B>:127–147, 1992
- JP Ruiz, IE Grossmann, <A href="https://doi.org/10.1016/j.compchemeng.2011.01.035">Using redundancy to strengthen the relaxation for the global optimization of MINLP problems</A>, <I>Computers & Chemical Engineering</I> <B>35</B>:2729–2740, 2011
- P Rumschinski, S Borchers, S Bosio, R Weismantel, R Findeisen, <A href="http://www.biomedcentral.com/1752-0509/4/69">Set-base dynamical parameter estimation and model invalidation for biochemical reaction networks</A>, <I>BMC Systems Biology</I> <b>4</b>:69, 2010
- NZ Shor, <A href="https://doi.org/10.1007/BF01070233">Class of global minimum bounds of polynomial functions</A>, <I>Cybernetics</I> <B>23</B>:731–734, 1987
- <A href="https://en.wikipedia.org/w/index.php?title=Sum-of-squares_optimization&oldid=929488354">Sum-of-squares optimization</A>, <i>Wikipedia</i>, accessed: 27-Jan-2020
.
*/

#ifndef MC__SQUAD_HPP
#define MC__SQUAD_HPP

#include <cassert>
#include <iomanip>
#include <iostream>
#include <list>
#include <map>
#include <set>
#include <tuple>
#include <vector>

#include "interval.hpp"
#include "spoly.hpp"
#include "spolybnd.hpp"

#define MC__SQUAD_CHECK
#undef MC__SQUAD_PROCESS_DEBUG

namespace mc
{
//! @brief C++ structure for ordering of monomial pairs
template <typename COMP = std::less<unsigned>>
struct lt_SQuad
{
  // Comparison operator
  template <typename KEY>
  bool
  operator()(
      std::pair<SMon<KEY, COMP> const*, SMon<KEY, COMP> const*> const& pMon1,
      std::pair<SMon<KEY, COMP> const*, SMon<KEY, COMP> const*> const& pMon2)
      const
  {
    // Order based on first monomial first
    if (lt_SMon<COMP>()(*pMon1.first, *pMon2.first)) return true;
    if (lt_SMon<COMP>()(*pMon2.first, *pMon1.first)) return false;
    // Order based on second monomial next
    if (lt_SMon<COMP>()(*pMon1.second, *pMon2.second)) return true;
    if (lt_SMon<COMP>()(*pMon2.second, *pMon1.second)) return false;
    // Pairs are identical on reaching this point
    return false;
  }
};

//! @brief C++ class for reformulation of sparse polynomial models as a set of
//! quadratic forms
////////////////////////////////////////////////////////////////////////
//! mc::SQuad is a C++ class for reformulation of sparse polynomial
//! models as a set of quadratic forms via the introduction of
//! auxiliary variables (lifting). Sparse monomial are defined using the
//! class mc::SPolyModel.
////////////////////////////////////////////////////////////////////////
template <typename KEY = unsigned, typename COMP = std::less<unsigned>>
class SQuad
////////////////////////////////////////////////////////////////////////
{
  template <typename K, typename C>
  friend std::ostream& operator<<(std::ostream&, SQuad<K, C> const&);

 public:
  typedef SMon<KEY, COMP> t_SMon;
  typedef SPoly<KEY, COMP> t_SPoly;
  typedef std::set<KEY, COMP> set_SVar;
  typedef std::set<t_SMon, lt_SMon<COMP>> set_SMon;
  typedef std::set<t_SMon const*, lt_pSMon<COMP>> set_pSMon;
  typedef std::map<t_SMon, double, lt_SMon<COMP>> map_SPoly;
  typedef std::pair<t_SMon const*, t_SMon const*> key_SQuad;
  typedef std::set<key_SQuad, lt_SQuad<COMP>> set_SQuad;
  typedef std::map<key_SQuad, double, lt_SQuad<COMP>> map_SQuad;
  typedef std::map<unsigned, t_SPoly> vecmap_SPoly;

  //! @brief Options of mc::SQuad -- those of each object, copied with it
  struct Options
  {
    //! @brief Reset options
    void
    reset()
    {
      BASIS   = MONOM;
      ORDER   = DEC;
      PREPROC = true;
      REDUC   = false;
      CHKTOL  = 1e-10;
      DISPLEN = 5;
    }

    //! @brief Constructor
    Options() { reset(); }

    //! @brief Assignment of mc::SQuad::Options
    Options&
    operator=(Options const& opt)
    {
      BASIS   = opt.BASIS;
      ORDER   = opt.ORDER;
      PREPROC = opt.PREPROC;
      REDUC   = opt.REDUC;
      CHKTOL  = opt.CHKTOL;
      DISPLEN = opt.DISPLEN;
      return *this;
    }

    //! @brief Available basis representations
    enum BASIS_TYPE
    {
      MONOM = 0,  //!< Monomial basis
      CHEB        //!< Chebyshev basis
    };

    //! @brief Available processing order
    enum ORDER_TYPE
    {
      INC = 0,  //!< By increasing order
      DEC       //!< By decreasing order
    };

    //! @brief Basis representation of the quadratic form
    int BASIS;
    //! @brief Processing order for the monomial terms
    int ORDER;
    //! @brief Whether to preprocess search by identifying bottleneck monomials
    bool PREPROC;
    //! @brief Whether to search for and append extra reduction constraints
    bool REDUC;
    //! @brief Tolerance for checking exactness of quadratic forms
    double CHKTOL;
    //! @brief Number of digits in output stream for sparse polynomial
    //! coefficients
    unsigned DISPLEN;
  };

 protected:
  //! @brief Storage of the options of an object of this class
  Options _ownopt;

 public:
  //! @brief Options of the object: its own, or those of the class derived from
  //! this one that it belongs to, which
  //!        may hold more (see the protected constructors)
  Options& options;

  //! @brief Exceptions of mc::SQuad
  class Exceptions
  {
   public:
    //! @brief Enumeration type for SQuad exception handling
    enum TYPE
    {
      INTERNAL = -33  //!< Internal error
    };
    //! @brief Constructor for error <a>ierr</a>
    Exceptions(TYPE ierr) : _ierr(ierr) {}
    //! @brief Error flag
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
        case INTERNAL:
        default:
          return "mc::SQuad\t Internal error";
      }
    }

   private:
    TYPE _ierr;
  };

 protected:
  //! @brief Set of monomials in quadratic forms
  set_SMon _SetMon;

  //! @brief Vector of active monomials during preprocessing
  std::vector<t_SMon> _ActMon;

  //! @brief Vector of sparse coefficient matrices defining the main quadratic
  //! forms
  std::vector<map_SQuad> _MatFct;

  //! @brief Set of variables treated as parameters: they belong to the
  //! coefficients, not to the monomials of the quadratic forms
  set_SVar _SetPar;

  //! @brief For each main quadratic form in _MatFct: position of its polynomial
  //! among those processed, and parameter monomial that multiplies it
  std::vector<std::pair<unsigned, t_SMon>> _ParFct;

  //! @brief Vector of sparse coefficient matrices defining the auxiliary
  //! quadratic forms
  std::vector<map_SQuad> _MatRed;

  //! @brief Vector of sparse coefficient matrices defining the postiive
  //! semi-defninite cuts
  std::vector<map_SQuad> _MatPSD;

 public:
  //! @brief Default Constructor
  SQuad() : options(_ownopt) {}

  //! @brief Copy constructor -- copies the options and the quadratic forms (the
  //! keys of their coefficient maps
  //!        point to the monomials of the copy)
  SQuad(SQuad<KEY, COMP> const& other) : options(_ownopt)
  {
    options = other.options;
    _copy(other);
  }

  //! @brief Copy assignment -- copies the options and the quadratic forms
  SQuad<KEY, COMP>&
  operator=(SQuad<KEY, COMP> const& other)
  {
    if (this != &other)
    {
      _reset();
      options = other.options;
      _copy(other);
    }
    return *this;
  }

 protected:
  //! @brief Constructor for a derived class whose options <a>opt</a> extend
  //! those of this class: the object reads
  //!        its options there. The options may not be constructed yet, and are
  //!        not accessed here
  explicit SQuad(Options& opt) : options(opt) {}

  //! @brief Copy constructor for a derived class whose options <a>opt</a>
  //! extend those of this class: copies the
  //!        quadratic forms of <a>other</a>, and leaves the options to the
  //!        derived class
  SQuad(SQuad<KEY, COMP> const& other, Options& opt) : options(opt)
  {
    _copy(other);
  }

 public:
  //! @brief Destructor
  virtual ~SQuad() { _reset(); }

  //! @brief Declare the variables <a>Par</a> as parameters, in place of any
  //! declared before: they are treated like coefficients in the polynomials
  //! processed afterwards, and do not take part in the monomials of the
  //! quadratic forms. A polynomial then has one quadratic form for each
  //! distinct parameter monomial in its terms (see ParFct). Call without
  //! argument for no parameter. To be set before the first polynomial is
  //! processed; kept by reset
  void
  set_parameter(set_SVar const& Par = set_SVar())
  {
    _SetPar = Par;
  }

  //! @brief Retreive reference to set of parameters
  set_SVar const&
  SetPar() const
  {
    return _SetPar;
  }

  //! @brief Process the sparse polynomials in array <a>pPol</a> indexed by
  //! <a>ndxSPol</a> -- in the basis <a>BASIS</a>; if negative, a sparse
  //! polynomial (mc::SPoly) is in its own basis, and a polynomial of another
  //! type in options.BASIS (as in the other overloads)
  template <typename POL>
  double process(std::set<unsigned> const& ndxSPol, POL const* pSPol,
                 map_SPoly const& (POL::*mapmon)() const, int const BASIS = -1,
                 bool const CHECK = false);

  //! @brief Process the <a>nPol</a> sparse polynomials in array <a>pPol</a>
  template <typename POL>
  double process(unsigned const nSPol, POL const* pSPol,
                 map_SPoly const& (POL::*mapmon)() const, int const BASIS = -1,
                 bool const CHECK = false);

  //! @brief Process the sparse polynomial <a>Pol</a>
  template <typename POL>
  double process(POL const& SPol, map_SPoly const& (POL::*mapmon)() const,
                 int const BASIS = -1, bool const CHECK = false);

  //! @brief Decompose the quadratic expression <a>mat</a> into separable
  //! expressions
  std::list<map_SQuad> separate(map_SQuad const& mat) const;

  //! @brief Factorize the quadratic expression <a>mat</a> using eigenvalue
  //! decomposition
  std::multimap<double, map_SPoly> factorize(map_SQuad const& mat) const;

  //! @brief Generate positive semi-definite cuts to tighten the quadratic
  //! reformulation: for two monomials of the vector whose squares and
  //! product are in the forms, the squares of their difference and of their
  //! sum are not negative; with <a>threevar</a>, likewise the squares of the
  //! four signed sums of three such monomials. In the monomial basis, the
  //! square of a sum of monomials whose exponents are all even is left out:
  //! these monomials and their products are not negative, and neither is
  //! the sum of the products, provided that the variables that stand for
  //! such monomials in a relaxation have ranges that are not negative
  void tighten(bool const threevar = false);

  //! @brief Check quadratic form expressions by comparing with the polynomials
  //! they were processed from -- in the basis <a>BASIS</a>, or as in process if
  //! negative
  template <typename POL>
  double
  check(unsigned const nSPol, POL const* pSPol,
        map_SPoly const& (POL::*mapmon)() const, int const BASIS = -1) const
  {
    if (_SetPar.empty()) return _check(nSPol, pSPol, mapmon, BASIS);
    std::vector<t_SPoly> vSplit;
    _split(nSPol, pSPol, mapmon, BASIS, vSplit, nullptr);
    return _check(vSplit.size(), vSplit.data(), &t_SPoly::mapmon,
                  -1);  // each in its own basis
  }

  //! @brief Erase the quadratic forms of the polynomial at position <a>pos</a>
  //! among those processed -- the polynomials after it move up one position
  //! (see ParFct)
  void
  erase_fct(unsigned const pos)
  {
    for (unsigned k = _MatFct.size(); k > 0; --k)
    {
      if (_ParFct[k - 1].first != pos) continue;
      _MatFct.erase(_MatFct.begin() + (k - 1));
      _ParFct.erase(_ParFct.begin() + (k - 1));
    }
    for (auto& [ipol, parmon] : _ParFct)
      if (ipol > pos) --ipol;
  }

  //! @brief Retreive reference to vector of sparse coefficient matrices
  //! defining the main quadratic forms
  std::vector<map_SQuad> const&
  MatFct() const
  {
    return _MatFct;
  }

  //! @brief Retreive, for each main quadratic form in MatFct and in the same
  //! order, the position of its polynomial among those processed and the
  //! parameter monomial that multiplies it (in the basis of the polynomials
  //! processed). Without parameters, the monomial is constant and the position
  //! is the one in MatFct; with parameters (see set_parameter), a polynomial
  //! has one quadratic form for each distinct parameter monomial in its terms,
  //! at consecutive positions
  std::vector<std::pair<unsigned, t_SMon>> const&
  ParFct() const
  {
    return _ParFct;
  }

  //! @brief Number of polynomials with quadratic forms in MatFct
  unsigned
  nFct() const
  {
    return _ParFct.empty() ? 0 : _ParFct.back().first + 1;
  }

  //! @brief Retreive reference to vector of sparse coefficient matrices
  //! defining the auxiliary quadratic forms
  std::vector<map_SQuad> const&
  MatRed() const
  {
    return _MatRed;
  }

  //! @brief Retreive reference to vector of sparse coefficient matrices
  //! defining the positive semi-definite cuts
  std::vector<map_SQuad> const&
  MatPSD() const
  {
    return _MatPSD;
  }

  //! @brief Retreive reference to set of monomials in quadratic forms
  set_SMon const&
  SetMon() const
  {
    return _SetMon;
  }

  t_SPoly poly(map_SQuad const& quad) const;

  //! @brief Reset quadratic form expressions
  void
  reset()
  {
    _reset();
  }

 protected:
  //! @brief Reorder entries in a monomial pair
  key_SQuad& _reorder(key_SQuad&& pMon) const;

  //! @brief Create set of monomials for Chebyshev product between <a>mon1</a>
  //! and <a>mon2</a>
  set_SMon _prodmon(t_SMon const& mon1, t_SMon const& mon2) const;

  //! @brief Insert new entry in matrix <a>mat</a> corresponding to the mononial
  //! <a>pMon</a> in a product with the constant monomial and with corresponding
  //! coefficient <a>coef</a>
  bool _insert(map_SQuad& mat, t_SMon const* pMon, double const coef,
               bool const add = false);  //, bool const rem=false );

  //! @brief Insert new entry in matrix <a>mat</a> corresponding to the product
  //! between mononials <a>pLMon</a> and <a>pRMon</a> with corresponding
  //! coefficient <a>coef</a>
  bool _insert(map_SQuad& mat, t_SMon const* pLMon, t_SMon const* pRMon,
               double const coef, bool const add = false);

  //! @brief Insert new entry in matrix <a>mat</a> corresponding to the product
  //! between mononials <a>pLMon</a> and <a>pRMon</a> with corresponding
  //! coefficient <a>coef</a>, and insert the associated low-order terms in
  //! monomial map <a>mapmon</a>
  bool _insert(map_SQuad& mat, map_SPoly& mapmon, t_SMon const* pLMon,
               t_SMon const* pRMon, double const coef, bool const add = false);

  //! @brief Decompose <a>mon</a> into product of two monomials in
  //! <a>_SetMon</a> by expanding <a>_SetMon</a> as necessary
  key_SQuad _decompose(t_SMon const& mon);

  //! @brief Search for <a>mon</a> in <a>_SetMon</a> and append it to
  //! <a>_SetMon</a> if missing along reduction constraints in <a>_MatRed</a>
  typename set_SMon::iterator _subexpression(t_SMon const& mon);

  //! @brief Search for extra reduction constraints for <a>mon</a> and append
  //! them to <a>_MatRed</a>
  void _reduction(t_SMon const& mon);

  //! @brief Basis of polynomial <a>pol</a>: <a>BASIS</a>, or if negative, its
  //! own basis for a sparse polynomial (mc::SPoly) and options.BASIS for a
  //! polynomial of another type
  template <typename POL>
  int
  _basis(POL const& pol, int const BASIS) const
  {
    if (BASIS >= 0) return BASIS;
    if constexpr (std::is_same_v<POL, t_SPoly>)
      return pol.basis();
    else
      return options.BASIS;
  }

  //! @brief Process the <a>nPol</a> sparse polynomials in array <a>pPol</a>,
  //! each one into a new quadratic form
  template <typename POL>
  double _process(unsigned const nSPol, POL const* pSPol,
                  map_SPoly const& (POL::*mapmon)() const, int const BASIS,
                  bool const CHECK);

  //! @brief Split the <a>nPol</a> sparse polynomials in array <a>pPol</a> by
  //! parameter monomial: each polynomial gives one polynomial in the other
  //! variables for each distinct parameter monomial in its terms, appended to
  //! <a>vSplit</a> in increasing order of these monomials (a single one, for
  //! the constant monomial, if it has no parameter or no term). The position of
  //! the polynomial, counted from <a>pos</a>, and the parameter monomial are
  //! appended to <a>ParSplit</a> if given; the polynomials are in the basis
  //! <a>BASIS</a> (see _basis), and so are those they are split into
  template <typename POL>
  void _split(unsigned const nSPol, POL const* pSPol,
              map_SPoly const& (POL::*mapmon)() const, int const BASIS,
              std::vector<t_SPoly>& vSplit,
              std::vector<std::pair<unsigned, t_SMon>>* ParSplit,
              unsigned const pos = 0) const;

  //! @brief Preprocess the sparse polynomials in array <a>pPol</a> to identify
  //! key "bottlemeck" monomials
  template <typename POL>
  void _preprocess(unsigned const nSPol, POL const* pSPol,
                   map_SPoly const& (POL::*mapmon)() const,
                   int const BASIS = -1);

  //! @brief Check quadratic form expressions by comparing with Chebyshev model
  template <typename POL>
  double _check(unsigned const nSPol, POL const* pSPol,
                map_SPoly const& (POL::*mapmon)() const, int const BASIS) const;

  //! @brief Check if a term exist in current quadratic forms
  bool _find(t_SMon const* pMon1, t_SMon const* pMon2) const;

  //! @brief Check possible decompositions using existing monomial in _SetMon
  void _candidates(set_SQuad& CandidateDec, t_SMon const& mon) const;

  //! @brief Check if monomial maps are all empty
  bool _empty(vecmap_SPoly const& vecSPol) const;

  //! @brief Select next monomial to be processed in vector of monomial maps
  std::tuple<unsigned, t_SMon, double> _next(vecmap_SPoly const& vecSPol) const;

  //  //! @brief Pre-populate _SetMon using a repetitive global bottleneck
  //  strategy template <typename POL> void _precompute_bottlenecks
  //    ( unsigned const nSPol, POL const* pSPol, map_SPoly const&
  //    (POL::*mapmon)() const,
  //      int const BASIS );

  //! @brief Identify the bottleneck monomial in a set with basis-specific
  //! heuristics
  t_SMon _get_bottleneck(std::vector<t_SMon> const& mons,
                         int const BASIS) const;

  //! @brief Split a monomial using the identified bottleneck strategy
  std::pair<t_SMon, t_SMon> _split_bottleneck(
      t_SMon const& m, t_SMon const& bottleneck_mon) const;

  //! @brief Reset the quadratic form
  void _reset();

  //! @brief Copy the monomials and quadratic forms of <a>other</a>, with keys
  //! remapped to the
  //!        monomials of this object; the options are not copied
  void _copy(SQuad<KEY, COMP> const& other);
};

////////////////////////////////////////////////////////////////////////

template <typename KEY, typename COMP>
inline std::ostream&
operator<<(std::ostream& out, SQuad<KEY, COMP> const& quad)
{
  const int BASIS        = quad.options.BASIS;
  const unsigned DISPLEN = quad.options.DISPLEN;
  out << std::scientific << std::setprecision(DISPLEN) << std::right;

  // Output set of monomials
  out << std::endl << "  " << quad._SetMon.size() << " Monomials: [ ";
  for (auto const& mon : quad._SetMon) out << mon.display(BASIS) << " ";
  out << "]" << std::endl;

  // Output quadratic forms
  if (!quad._SetPar.empty())
  {
    out << std::endl
        << "  " << quad._SetPar.size() << " Parameter"
        << (quad._SetPar.size() == 1 ? "" : "s") << ": [ ";
    for (auto const& par : quad._SetPar)
      out << SMon<KEY, COMP>(par).display(BASIS) << " ";
    out << "]" << std::endl;
  }
  unsigned count = 0;
  for (auto const& mat : quad._MatFct)
  {
    auto const& [ipol, parmon] = quad._ParFct.at(count++);
    out << std::endl << "  Quadratic form for P[" << ipol << "]";
    if (parmon.tord) out << ", multiplied by " << parmon.display(BASIS);
    out << ":" << std::endl;
    for (auto const& term : mat)
      out << "   " << std::right << std::setw(DISPLEN + 7) << term.second
          << "   "
          << " ( " << term.first.first->display(BASIS) << " ; "
          << term.first.second->display(BASIS) << " )" << std::endl;
  }
  count = 0;
  for (auto const& mat : quad._MatRed)
  {
    out << std::endl
        << "  Auxiliary quadratic form #" << ++count << ":" << std::endl;
    for (auto const& term : mat)
      out << "   " << std::right << std::setw(DISPLEN + 7) << term.second
          << "   "
          << " ( " << term.first.first->display(BASIS) << " ; "
          << term.first.second->display(BASIS) << " )" << std::endl;
  }
  count = 0;
  for (auto const& mat : quad._MatPSD)
  {
    out << std::endl
        << "  Positive semi-definite cut #" << ++count << ":" << std::endl;
    for (auto const& term : mat)
      out << "   " << std::right << std::setw(DISPLEN + 7) << term.second
          << "   "
          << " ( " << term.first.first->display(BASIS) << " ; "
          << term.first.second->display(BASIS) << " )" << std::endl;
  }
  return out;
}

template <typename KEY, typename COMP>
inline bool
SQuad<KEY, COMP>::_find(t_SMon const* pMon1, t_SMon const* pMon2) const
{
  for (auto const& mat : _MatFct)
    if (mat.count(std::make_pair(pMon1, pMon2))) return true;
  for (auto const& mat : _MatRed)
    if (mat.count(std::make_pair(pMon1, pMon2))) return true;
  return false;
}

template <typename KEY, typename COMP>
inline void
SQuad<KEY, COMP>::tighten(bool const threevar)
{
  _MatPSD.clear();

  // A monomial that is not negative whatever its variables: in the monomial
  // basis, one whose exponents are all even -- the constant monomial too.
  // The square of a sum of such monomials is left out: the monomials and
  // their products are not negative, and neither is the sum of the products
  auto const nonneg = [this](t_SMon const& mon)
  { return options.BASIS == Options::MONOM && mon.gcexp() % 2 == 0; };

  auto itmon1 = _SetMon.cbegin();
  for (; itmon1 != _SetMon.cend(); ++itmon1)
  {
    // check square monomial *itmon1 participating
    if (itmon1->tord && !_find(&*itmon1, &*itmon1)) continue;
    auto itmon2 = itmon1;
    for (++itmon2; itmon2 != _SetMon.cend(); ++itmon2)
    {
      // check square monomial *itmon2 and cross-term *itmon1.*itmon2
      // participating
      if ((itmon1->tord && !_find(&*itmon1, &*itmon2)) ||
          !_find(&*itmon2, &*itmon2))
        continue;

      // squares of the difference and of the sum of the two monomials
      map_SQuad diff12, sum12;
      [[maybe_unused]] bool const ins1 =
          _insert(diff12, &*itmon1, &*itmon1, 1.) &&
          _insert(diff12, &*itmon2, &*itmon2, 1.) &&
          _insert(diff12, &*itmon1, &*itmon2, -2.);
      assert(ins1);
      [[maybe_unused]] bool const ins2 =
          _insert(sum12, &*itmon1, &*itmon1, 1.) &&
          _insert(sum12, &*itmon2, &*itmon2, 1.) &&
          _insert(sum12, &*itmon1, &*itmon2, 2.);
      assert(ins2);

      // add positive-definite cuts
      bool const nonneg12 = nonneg(*itmon1) && nonneg(*itmon2);
      _MatPSD.push_back(diff12);
      if (!nonneg12) _MatPSD.push_back(sum12);

      if (!threevar) continue;
      auto itmon3 = itmon2;
      for (++itmon3; itmon3 != _SetMon.cend(); ++itmon3)
      {
        // check square monomial *itmon3 and cross-terms *itmon1.*itmon3 and
        // *itmon2.*itmon3 participating
        if ((itmon1->tord && !_find(&*itmon1, &*itmon3)) ||
            !_find(&*itmon2, &*itmon3) || !_find(&*itmon3, &*itmon3))
          continue;

        // add positive-definite cuts: squares of the four signed sums
        _MatPSD.push_back(diff12);
        auto& mat3 = _MatPSD.back();
        [[maybe_unused]] bool const ins3 =
            _insert(mat3, &*itmon3, &*itmon3, 1.) &&
            _insert(mat3, &*itmon1, &*itmon3, -2.) &&
            _insert(mat3, &*itmon2, &*itmon3, 2.);
        assert(ins3);
        _MatPSD.push_back(diff12);
        auto& mat4 = _MatPSD.back();
        [[maybe_unused]] bool const ins4 =
            _insert(mat4, &*itmon3, &*itmon3, 1.) &&
            _insert(mat4, &*itmon1, &*itmon3, 2.) &&
            _insert(mat4, &*itmon2, &*itmon3, -2.);
        assert(ins4);
        _MatPSD.push_back(sum12);
        auto& mat5 = _MatPSD.back();
        [[maybe_unused]] bool const ins5 =
            _insert(mat5, &*itmon3, &*itmon3, 1.) &&
            _insert(mat5, &*itmon1, &*itmon3, -2.) &&
            _insert(mat5, &*itmon2, &*itmon3, -2.);
        assert(ins5);
        if (nonneg12 && nonneg(*itmon3)) continue;
        _MatPSD.push_back(sum12);
        auto& mat6 = _MatPSD.back();
        [[maybe_unused]] bool const ins6 =
            _insert(mat6, &*itmon3, &*itmon3, 1.) &&
            _insert(mat6, &*itmon1, &*itmon3, 2.) &&
            _insert(mat6, &*itmon2, &*itmon3, 2.);
        assert(ins6);
      }
    }
  }
}

template <typename KEY, typename COMP>
inline std::list<typename SQuad<KEY, COMP>::map_SQuad>
SQuad<KEY, COMP>::separate(map_SQuad const& mat) const
{
  // The separable parts are those of the cuts for quadratic forms
  // (mc::SPolyBnd)
  return SPolyBnd<Interval, KEY, COMP>::separate(mat);
}

template <typename KEY, typename COMP>
inline std::multimap<double, typename SQuad<KEY, COMP>::map_SPoly>
SQuad<KEY, COMP>::factorize(map_SQuad const& mat) const
{
  // The eigenvalue decomposition is that of the cuts for quadratic forms
  // (mc::SPolyBnd)
  std::multimap<double, map_SPoly> eigdec =
      SPolyBnd<Interval, KEY, COMP>::factorize(mat);

#ifdef MC__SQUAD_DEBUG_SEPARATE
  unsigned i = 0;
  for (auto const& [eigval, eigterm] : eigdec)
  {
    std::cout << std::endl
              << "  Eigen-direction #" << ++i << ": " << std::scientific
              << std::right << std::setw(options.DISPLEN + 7) << eigval
              << std::endl;
    for (auto const& [mon, coord] : eigterm)
      std::cout << "  " << mon.display(options.BASIS) << ": " << std::right
                << std::setw(options.DISPLEN + 7) << coord << std::endl;
  }
#endif

  return eigdec;
}

template <typename KEY, typename COMP>
inline typename SQuad<KEY, COMP>::t_SPoly
SQuad<KEY, COMP>::poly(map_SQuad const& quad) const
{
  // The polynomial in the basis of the quadratic forms
  t_SPoly pol(typename t_SPoly::t_poly(), options.BASIS);
  for (auto const& [ijmon, coef] : quad)
    pol += t_SPoly(std::make_pair(*ijmon.first, coef), options.BASIS) *
           t_SPoly(std::make_pair(*ijmon.second, 1e0), options.BASIS);
#ifdef MC__SQUAD_DEBUG_CHECK
  std::cout << "\n  Converted polynomial:" << pol;
#endif
  return pol;
}

template <typename KEY, typename COMP>
template <typename POL>
inline double
SQuad<KEY, COMP>::_check(unsigned const nSPol, POL const* pSPol,
                         map_SPoly const& (POL::*mapmon)() const,
                         int const BASIS) const
{
  assert(nSPol <= _MatFct.size());
  double sumdiff = 0e0;
#ifdef MC__SQUAD_DEBUG_CHECK
  std::cout << *this << std::endl;
#endif

  // Process entries in _SetMon, as polynomials in the basis of the quadratic
  // forms
  std::map<t_SMon, t_SPoly, lt_SMon<COMP>> mmon;
  for (auto const& mon : _SetMon)
  {
    mmon[mon] = t_SPoly(std::make_pair(mon, 1e0), options.BASIS);
#ifdef MC__SQUAD_DEBUG_CHECK
    std::cout << mmon[mon];
#endif
  }

  // Check entries in _MatFct
  auto itmat = _MatFct.begin();
  std::advance(itmat, _MatFct.size() - nSPol);
  for (unsigned i = 0; nSPol && itmat != _MatFct.end(); ++itmat, ++i)
  {
    // The polynomial in the basis it is given in, converted to that of the
    // quadratic forms
    t_SPoly spe((pSPol[i].*mapmon)(), _basis(pSPol[i], BASIS));
    spe.convert(options.BASIS);
    for (auto const& [ijmon, coef] : *itmat)
      spe -= coef * mmon[*ijmon.first] * mmon[*ijmon.second];
#ifdef MC__SQUAD_DEBUG_CHECK
    std::cout << "\n  Quadratic form of P[" << _MatFct.size() - nSPol + i
              << "]:" << spe;
#endif
    double locdiff = 0;
    for (auto const& [mon, coef] : spe.mapmon()) locdiff += std::fabs(coef);
    if (std::fabs(locdiff) > options.CHKTOL)
      std::cerr << "\n  Error in quadratic form of P["
                << _MatFct.size() - nSPol + i << "]:" << spe;
    sumdiff += locdiff;
  }

  // Check entries in _MatRed
  itmat = _MatRed.begin();
  for (unsigned i = 0; itmat != _MatRed.end(); ++itmat, ++i)
  {
    t_SPoly spe;
    for (auto const& [ijmon, coef] : *itmat)
    {
      spe += coef * mmon[*ijmon.first] * mmon[*ijmon.second];
    }
#ifdef MC__SQUAD_DEBUG_CHECK
    std::cout << " \n Auxiliary quadratic form #" << i << spe;
#endif
    double locdiff = 0;
    for (auto const& [mon, coef] : spe.mapmon()) locdiff += std::fabs(coef);
    if (std::fabs(locdiff) > options.CHKTOL)
      std::cerr << " \n Error in auxiliary quadratic form #" << i << spe;
    sumdiff += locdiff;
  }

  // Check entries in _MatPSD
  itmat = _MatPSD.begin();
  for (unsigned i = 0; itmat != _MatPSD.end(); ++itmat, ++i)
  {
    t_SPoly spe;
    for (auto const& [ijmon, coef] : *itmat)
    {
      spe += coef * mmon[*ijmon.first] * mmon[*ijmon.second];
    }
#ifdef MC__SQUAD_DEBUG_CHECK
    std::cout << " \n Positive semi-definite quadratic form #" << i << spe;
#endif
    double locdiff = 0;
    for (auto const& [mon, coef] : spe.mapmon()) locdiff += std::fabs(coef);
    if (std::fabs(locdiff) > options.CHKTOL)
      std::cerr << " \n Error in auxiliary quadratic form #" << i << spe;
    sumdiff += locdiff;
  }

  return sumdiff;
}

template <typename KEY, typename COMP>
template <typename POL>
inline double
SQuad<KEY, COMP>::process(std::set<unsigned> const& ndxSPol, POL const* pSPol,
                          map_SPoly const& (POL::*mapmon)() const,
                          int const BASIS, bool const CHK)
{
  std::vector<POL> vpSPol;
  vpSPol.reserve(ndxSPol.size());
  for (unsigned const& i : ndxSPol) vpSPol.push_back(pSPol[i]);
  return process(ndxSPol.size(), vpSPol.data(), mapmon, BASIS, CHK);
}

template <typename KEY, typename COMP>
template <typename POL>
inline double
SQuad<KEY, COMP>::process(POL const& SPol,
                          map_SPoly const& (POL::*mapmon)() const,
                          int const BASIS, bool const CHK)
{
  return process(1, &SPol, mapmon, BASIS, CHK);
}

template <typename KEY, typename COMP>
inline bool
SQuad<KEY, COMP>::_empty(vecmap_SPoly const& vecSPol) const
{
  for (auto const& [ndx, SPol] : vecSPol)
    if (!SPol.mapmon().empty()) return false;
  return true;
}

template <typename KEY, typename COMP>
inline std::tuple<unsigned, typename SQuad<KEY, COMP>::t_SMon, double>
SQuad<KEY, COMP>::_next(vecmap_SPoly const& vecSPol) const
{
  // Locate first non-empty monomial map
  auto itnext = vecSPol.cbegin();
  for (; itnext != vecSPol.cend(); ++itnext)
  {
    auto const& mapnext = itnext->second.mapmon();
    if (!mapnext.empty()) break;
  }

  // Locate monomial map with next element
  auto ittry = itnext;
  for (++ittry; ittry != vecSPol.cend(); ++ittry)
  {
    auto const& mapnext = itnext->second.mapmon();
    auto const& maptry  = ittry->second.mapmon();
    // t_SMon const& monnext = mapnext.begin()->first;
    if (maptry.empty()) continue;
    switch (options.ORDER)
    {
      case Options::INC:
#ifdef MC__SQUAD_DEBUG_NEXT
        std::cout << "SQuad::_next: Comparing "
                  << maptry.cbegin()->first.display(options.BASIS) << " <? "
                  << mapnext.cbegin()->first.display(options.BASIS)
                  << std::endl;
#endif
        if (lt_SMon<COMP>()(maptry.cbegin()->first, mapnext.cbegin()->first))
          itnext = ittry;
        break;
      case Options::DEC:
#ifdef MC__SQUAD_DEBUG_NEXT
        std::cout << "SQuad::_next: Comparing "
                  << mapnext.crbegin()->first.display(options.BASIS) << " <? "
                  << maptry.crbegin()->first.display(options.BASIS)
                  << std::endl;
#endif
        if (lt_SMon<COMP>()(mapnext.crbegin()->first, maptry.crbegin()->first))
          itnext = ittry;
        break;
    }
  }

  // Return next element
  assert(itnext != vecSPol.end());
  auto const& mapnext = itnext->second.mapmon();
#ifdef MC__SQUAD_DEBUG_NEXT
  std::cout << "SQuad::_next: Selected "
            << mapnext.crbegin()->first.display(options.BASIS) << std::endl;
#endif
  switch (options.ORDER)
  {
    default:
    case Options::INC:
      return std::make_tuple(itnext->first, mapnext.cbegin()->first,
                             mapnext.cbegin()->second);
    case Options::DEC:
      return std::make_tuple(itnext->first, mapnext.crbegin()->first,
                             mapnext.crbegin()->second);
  }
}

//! @brief Pre-populate _SetMon using a repetitive global bottleneck strategy
template <typename KEY, typename COMP>
template <typename POL>
inline void
SQuad<KEY, COMP>::_preprocess(unsigned const nSPol, POL const* pSPol,
                              map_SPoly const& (POL::*mapmon)() const,
                              int const BASIS_)
{
  int const BASIS = (BASIS_ < 0 ? options.BASIS : BASIS_);
  _ActMon.clear();
  for (unsigned i = 0; i < nSPol; ++i)
  {
    auto const& poly_map = (pSPol[i].*mapmon)();
    for (auto const& [mon, coef] : poly_map)
      // Participating variables already registered _SetMon
      if (mon.tord > 2) _ActMon.push_back(mon);
  }

  // Iteratively find and extract bottlenecks
  bool improvement = true;
  while (improvement && !_ActMon.empty())
  {
    // A. Identify the global bottleneck in the current set
    t_SMon bMon = _get_bottleneck(_ActMon, BASIS);
    if (bMon.tord < 1)
    {
      improvement = false;
      break;
    }

    // B. Register bottleneck AND generate reduction constraints
    _subexpression(bMon);

    // C. Update the active list in-place by splitting terms using this
    // bottleneck
    bool bottleneck_used = false;

    // We iterate dynamically. New parts added via push_back will be processed
    // in the next outer 'while' loop pass (or immediate check if index logic
    // allows, but strictly checking against current 'b_mon' is safe and
    // greedy).
    for (size_t i = 0; i < _ActMon.size();)
    {
      t_SMon& Mon = _ActMon[i];

      // Check intersection/split validity
      if (bMon.inter(Mon))
      {
        auto&& [lMon, rMon] = _split_bottleneck(Mon, bMon);

        // Valid Split Occurred
        if (lMon.tord > 0 && rMon.tord > 0)
        {
          bottleneck_used = true;

          // Determine which parts need to stay in the active list
          bool lKeep = (lMon.tord > 2 && lMon != bMon);
          bool rKeep = (rMon.tord > 2 && rMon != bMon);

          if (lKeep && rKeep)
          {
            // Keep both: Overwrite current position with first, append second
            _ActMon[i] = lMon;
            _ActMon.push_back(rMon);
            i++;
          }
          else if (lKeep)
          {
            // Keep only first: Overwrite current
            _ActMon[i] = lMon;
            i++;
          }
          else if (rKeep)
          {
            // Keep only second: Overwrite current
            _ActMon[i] = rMon;
            i++;
          }
          else
          {
            // Keep neither (both fully reduced or equal to bMon):
            // Remove current element by swapping with the last element
            if (i + 1 != _ActMon.size()) _ActMon[i] = _ActMon.back();
            _ActMon.pop_back();
            // Do NOT increment 'i'; we must re-evaluate the element swapped in
            // from the back
          }
          continue;  // Continue inner loop
        }
      }

      // No split occurred, move to next
      i++;
    }

    if (!bottleneck_used) improvement = false;
  }
}

//! @brief Identify bottleneck with basis-specific heuristics
template <typename KEY, typename COMP>
inline typename SQuad<KEY, COMP>::t_SMon
SQuad<KEY, COMP>::_get_bottleneck(std::vector<t_SMon> const& mons,
                                  int const BASIS) const
{
  std::map<t_SMon, double, lt_SMon<COMP>> scores;

  for (size_t i = 0; i < mons.size(); ++i)
  {
    for (size_t j = i + 1; j < mons.size(); ++j)
    {
      // 1. Compute GCD (Candidate Bottleneck)
      t_SMon common;
      for (auto const& [var, ord] : mons[i].expr)
      {
        auto it = mons[j].expr.find(var);
        if (it != mons[j].expr.end())
        {
          unsigned min_ord = std::min(ord, it->second);
          if (min_ord > 0) common.expr[var] = min_ord;
        }
      }

      common.tord = 0;
      for (auto const& pair : common.expr) common.tord += pair.second;
      if (common.tord < 1) continue;

      // 2. Score the Candidate
      double points = 1.0;

      if (BASIS == Options::CHEB)
      {
        // In Chebyshev, check the "pollution" terms for both parents
        // Parent 1 split: T_N -> T_B * T_{N-B}  => Pollution T_|N-2B|
        // We penalize if |N-2B| is large, favoring splits where B ~ N/2

        // Simple penalty: Inverse of the pollution degree
        // (Logic assumes univariate or additive total order approximation)
        int poll1 = std::abs((int)mons[i].tord - 2 * (int)common.tord);
        int poll2 = std::abs((int)mons[j].tord - 2 * (int)common.tord);

        // If pollution is 0 (perfect square) or 1, give bonus
        if (poll1 <= 1)
          points += 0.5;
        else
          points -= 0.1 * poll1;  // Penalize high-order pollution
        if (poll2 <= 1)
          points += 0.5;
        else
          points -= 0.1 * poll2;
      }

      scores[common] += points;
    }
  }

  // Find best score
  t_SMon best_mon;
  double max_score = -1e9;

  for (auto const& [mon, score] : scores)
  {
    if (score > max_score)
    {
      max_score = score;
      best_mon  = mon;
    }
    else if (std::abs(score - max_score) < 1e-6)
    {
      // Tie-break: Monomial prefers higher degree; Chebyshev prefers lower
      // (safer)
      if (BASIS == Options::MONOM && mon.tord > best_mon.tord)
        best_mon = mon;
      else if (BASIS == Options::CHEB && mon.tord < best_mon.tord)
        best_mon = mon;
    }
  }

  if (max_score <= 0 && !mons.empty() && BASIS == Options::MONOM)
    return mons[0];
  // _get_bottleneck is not called for BASIS == Options::CHEB (guarded at call
  // site)

  return best_mon;
}

//! @brief Split a monomial using the identified bottleneck strategy
//! Returns a pair {xi1, xi2} such that m = xi1 * xi2
template <typename KEY, typename COMP>
inline std::pair<typename SQuad<KEY, COMP>::t_SMon,
                 typename SQuad<KEY, COMP>::t_SMon>
SQuad<KEY, COMP>::_split_bottleneck(t_SMon const& m,
                                    t_SMon const& bottleneck_mon) const
{
  // Case 1: The bottleneck perfectly divides the target monomial
  if (bottleneck_mon.subseteq(m))
    // m = bottleneck * (m / bottleneck)
    // operator- in SMon performs exponent subtraction (division)
    return {bottleneck_mon, m - bottleneck_mon};

  // Case 2: The bottleneck only partially divides the target
  // We extract the GCD(m, bottleneck) as the split factor
  t_SMon common;
  for (auto const& [var, ord] : m.expr)
  {
    auto it = bottleneck_mon.expr.find(var);
    if (it != bottleneck_mon.expr.end())
    {
      unsigned min_ord = std::min(ord, it->second);
      if (min_ord > 0) common.expr[var] = min_ord;
    }
  }

  common.tord = 0;
  for (auto const& pair : common.expr) common.tord += pair.second;
  if (common.tord > 0) return {common, m - common};

  // Case 3: No overlap (should not happen if bottleneck logic is sound, but
  // safe fallback) Return m and 1 (identity)
  return {m, t_SMon()};
}

template <typename KEY, typename COMP>
template <typename POL>
inline void
SQuad<KEY, COMP>::_split(unsigned const nSPol, POL const* pSPol,
                         map_SPoly const& (POL::*mapmon)() const,
                         int const BASIS, std::vector<t_SPoly>& vSplit,
                         std::vector<std::pair<unsigned, t_SMon>>* ParSplit,
                         unsigned const pos) const
{
  for (unsigned i = 0; i < nSPol; ++i)
  {
    // terms of the polynomial by parameter monomial, in the basis of the
    // polynomial
    t_SPoly const empty(typename t_SPoly::t_poly(), _basis(pSPol[i], BASIS));
    std::map<t_SMon, t_SPoly, lt_SMon<COMP>> split;
    for (auto const& [mon, coef] : (pSPol[i].*mapmon)())
    {
      t_SMon parmon, varmon;
      for (auto const& [var, ord] : mon.expr)
      {
        t_SMon& part   = (_SetPar.count(var) ? parmon : varmon);
        part.expr[var] = ord;
        part.tord += ord;
      }
      split.try_emplace(parmon, empty).first->second +=
          std::make_pair(varmon, coef);
    }
    if (split.empty()) split.try_emplace(t_SMon(), empty);
    for (auto const& [parmon, pol] : split)
    {
      vSplit.push_back(pol);
      if (ParSplit) ParSplit->push_back(std::make_pair(pos + i, parmon));
    }
  }
}

template <typename KEY, typename COMP>
template <typename POL>
inline double
SQuad<KEY, COMP>::process(unsigned const nSPol, POL const* pSPol,
                          map_SPoly const& (POL::*mapmon)() const,
                          int const BASIS, bool const CHK)
{
  unsigned const pos = nFct();

  // Without parameters: one quadratic form for each polynomial
  if (_SetPar.empty())
  {
    for (unsigned i = 0; i < nSPol; ++i)
      _ParFct.push_back(std::make_pair(pos + i, t_SMon()));
    return _process(nSPol, pSPol, mapmon, BASIS, CHK);
  }

  // With parameters: one quadratic form for each distinct parameter monomial of
  // each polynomial
  std::vector<t_SPoly> vSplit;
  _split(nSPol, pSPol, mapmon, BASIS, vSplit, &_ParFct, pos);
  return _process(vSplit.size(), vSplit.data(), &t_SPoly::mapmon, -1,
                  CHK);  // each in its own basis
}

template <typename KEY, typename COMP>
template <typename POL>
inline double
SQuad<KEY, COMP>::_process(unsigned const nSPol, POL const* pSPol,
                           map_SPoly const& (POL::*mapmon)() const,
                           int const BASIS, bool const CHK)
{
  if (!nSPol) return (CHK ? _check(nSPol, pSPol, mapmon, BASIS) : 0.);

  // Initialize monomial vector with constant monomial and participating
  // variables
  _SetMon.insert(t_SMon());

  // Build monomial multimap
  vecmap_SPoly vecSPol;
  for (unsigned i = 0; i < nSPol; i++)
  {
    // Add new quadratic form and define corresponding pointer pmat
    unsigned ndxmat = _MatFct.size();
    _MatFct.push_back(map_SQuad());

    // Make local copy, in the basis the polynomial is given in, and convert to
    // that of the quadratic forms
    vecSPol[ndxmat] = t_SPoly((pSPol[i].*mapmon)(), _basis(pSPol[i], BASIS));
    vecSPol[ndxmat].convert(options.BASIS);

    // Insert all participating variables in monomial set
    _SetMon.insert(t_SMon());
    for (auto var : vecSPol[ndxmat].setvar()) _SetMon.insert(t_SMon(var));
  }

  // Preprocess to search for bottleneck monomials.
  // Note: _get_bottleneck is not implemented for the Chebyshev basis.
  // (it reads the monomials of the polynomials as they are given: in the basis
  // of the first one)
  if (options.PREPROC && options.BASIS == Options::MONOM)
    _preprocess(nSPol, pSPol, mapmon, _basis(pSPol[0], BASIS));

  // Iterate through monomial terms
  for (; !_empty(vecSPol);)
  {
    // Local copy of next monomial, then erase
    auto const [ndxmat, mon, coef] = _next(vecSPol);
#ifdef MC__SQUAD_DEBUG_DECOMP
    std::cout << "Processed: " << mon.display(options.BASIS) << std::endl;
#endif
    vecSPol[ndxmat].mapmon().erase(mon);
    auto& mat = _MatFct[ndxmat];

    // Monomial already present in _SetMon
    auto itmon = _SetMon.find(mon);
    if (itmon != _SetMon.end())
    {
#ifdef MC__SQUAD_DEBUG_DECOMP
      std::cout << "Inserted: " << itmon->display(options.BASIS) << " = "
                << _SetMon.cbegin()->display(options.BASIS) << " · "
                << itmon->display(options.BASIS) << std::endl;
#endif
      bool ins = _insert(mat, &(*itmon), coef, true);
#ifdef MC__SQUAD_CHECK
      assert(ins);
#endif
    }

    // Mononial needs further decomposition
    else
    {
      auto const& [plmon, prmon] = _decompose(mon);
#ifdef MC__SQUAD_CHECK
      assert(plmon && prmon);
#endif
#ifdef MC__SQUAD_DEBUG_DECOMP
      std::cout << "Inserted: " << mon.display(options.BASIS) << " = "
                << plmon->display(options.BASIS) << " · "
                << prmon->display(options.BASIS) << std::endl;
#endif
      bool ins =
          _insert(mat, vecSPol[ndxmat].mapmon(), plmon, prmon, coef, true);
#ifdef MC__SQUAD_CHECK
      assert(ins);
#endif
    }
  }

  return (CHK ? _check(nSPol, pSPol, mapmon, BASIS) : 0.);
}

template <typename KEY, typename COMP>
inline typename SQuad<KEY, COMP>::key_SQuad&
SQuad<KEY, COMP>::_reorder(key_SQuad&& pMon) const
{
  if (lt_SMon<COMP>()(*pMon.second, *pMon.first))
    std::swap(pMon.first, pMon.second);
  return pMon;
}

template <typename KEY, typename COMP>
inline typename SQuad<KEY, COMP>::set_SMon
SQuad<KEY, COMP>::_prodmon(t_SMon const& mon1, t_SMon const& mon2) const
{
#ifdef MC__SQUAD_DEBUG_PRODMON
  std::cout << "mon1:\n" << mon1.display(options.BASIS) << std::endl;
  std::cout << "mon2:\n" << mon2.display(options.BASIS) << std::endl;
#endif
  set_SMon prodmon;
  switch (options.BASIS)
  {
    // Monomial basis representation
    case Options::MONOM:
      prodmon.insert(mon1 + mon2);
      break;

    // Chebyshev basis representation
    case Options::CHEB:
      prodmon.insert(t_SMon());
      for (auto const& [ivar, iord] : (mon1 + mon2).expr)
      {
        set_SMon prodmon2;
        auto&& it1 = mon1.expr.find(ivar);
        auto&& it2 = mon2.expr.find(ivar);
        if (it1 != mon1.expr.end() && it2 != mon2.expr.end())
        {
          unsigned const& iord1 = it1->second;
          unsigned const& iord2 = it2->second;
          assert(iord1 && iord2);
          for (auto const& mon3 : prodmon)
          {
            prodmon2.insert(
                mon3 +
                t_SMon(iord1 + iord2, {std::make_pair(ivar, iord1 + iord2)}));
            if (iord1 > iord2)
              prodmon2.insert(
                  mon3 +
                  t_SMon(iord1 - iord2, {std::make_pair(ivar, iord1 - iord2)}));
            else if (iord1 < iord2)
              prodmon2.insert(
                  mon3 +
                  t_SMon(iord2 - iord1, {std::make_pair(ivar, iord2 - iord1)}));
            else
              prodmon2.insert(mon3);
          }
        }
        else if (it1 != mon1.expr.end())
        {
          unsigned const& iord1 = it1->second;
          assert(iord1);
          for (auto const& mon3 : prodmon)
            prodmon2.insert(mon3 +
                            t_SMon(iord1, {std::make_pair(ivar, iord1)}));
        }
        else
        {
          unsigned const& iord2 = it2->second;
          assert(iord2);
          for (auto const& mon3 : prodmon)
            prodmon2.insert(mon3 +
                            t_SMon(iord2, {std::make_pair(ivar, iord2)}));
        }
        std::swap(prodmon, prodmon2);
      }
      break;
  }
#ifdef MC__SQUAD_DEBUG_PRODMON
  std::cout << "monprod:\n";
  for (auto const& mon : prodmon)
    std::cout << mon.display(options.BASIS) << std::endl;
#endif
  return prodmon;
}

template <typename KEY, typename COMP>
inline bool
SQuad<KEY, COMP>::_insert(map_SQuad& mat, t_SMon const* pMon, double const coef,
                          bool const add)
{
  // New entry in quadratic form as product with constant monomial
#ifdef MC__SQUAD_DEBUG_DECOMP
  std::cerr << "SQuad::_insert, &mat = " << &mat << std::endl;
#endif
  auto [itmat, ins] = mat.insert(
      std::make_pair(std::make_pair(&(*_SetMon.cbegin()), pMon), coef));
  if (!ins && add)
  {
    itmat->second += coef;
    if (itmat->second == 0.) mat.erase(itmat);
  }
  return ins || add;
}

template <typename KEY, typename COMP>
inline bool
SQuad<KEY, COMP>::_insert(map_SQuad& mat, t_SMon const* pLMon,
                          t_SMon const* pRMon, double const coef,
                          bool const add)
{
  // New entry in quadratic form
  auto [itmat, ins] =
      mat.insert(std::make_pair(_reorder(std::make_pair(pLMon, pRMon)), coef));
  if (!ins && add)
  {
    itmat->second += coef;
    if (itmat->second == 0.) mat.erase(itmat);
  }
  return ins || add;
}

template <typename KEY, typename COMP>
inline bool
SQuad<KEY, COMP>::_insert(map_SQuad& mat, map_SPoly& mapmon,
                          t_SMon const* pLMon, t_SMon const* pRMon,
                          double const coef, bool const add)
{
  // Extra lower-order terms generate by Chebyshev product
  auto&& prodmon       = _prodmon(*pLMon, *pRMon);
  unsigned const nprod = prodmon.size();
  auto&& itmon         = prodmon.crbegin();
  for (++itmon; itmon != prodmon.crend(); ++itmon)
  {
    auto [itcmon, ins] = mapmon.insert(std::make_pair(*itmon, -coef));
    if (!ins) itcmon->second -= coef;
    if (itcmon->second == 0.) mapmon.erase(itcmon);
  }

  // New entry in quadratic form
  return _insert(mat, pLMon, pRMon, coef * nprod, add);
}

template <typename KEY, typename COMP>
inline void
SQuad<KEY, COMP>::_candidates(set_SQuad& CandidateDec, t_SMon const& mon) const
{
  for (auto&& mon2 : _SetMon)
  {
    if (!mon2.subseteq(mon)) continue;
    auto&& itmon3 = _SetMon.find(mon - mon2);
    if (itmon3 == _SetMon.end() ||
        (&mon2 != &*itmon3 && lt_SMon<COMP>()(mon2, *itmon3)))
      continue;
#ifdef MC__SQUAD_DEBUG_DECOMP
    std::cout << "Candidate: " << mon.display(options.BASIS) << " = "
              << mon2.display(options.BASIS) << " · "
              << itmon3->display(options.BASIS) << std::endl;
#endif
    CandidateDec.insert(std::make_pair(&mon2, &(*itmon3)));
  }
}

template <typename KEY, typename COMP>
inline typename SQuad<KEY, COMP>::key_SQuad
SQuad<KEY, COMP>::_decompose(t_SMon const& mon)
{
  // Possible decompositions using existing monomial in _SetMon
  set_SQuad CandidateDec;
  _candidates(CandidateDec, mon);

  // Case 1: Monomial can be decomposed in terms of existing monomial in _SetMon
  if (!CandidateDec.empty())
  {
#ifdef MC__SQUAD_DEBUG_DECOMP
    std::cout << "Decomposed: " << mon.display(options.BASIS) << " = "
              << CandidateDec.rbegin()->first->display(options.BASIS) << " · "
              << CandidateDec.rbegin()->second->display(options.BASIS)
              << std::endl;
#endif
    // Prefered candidate is based on order defined by lt_SQuad
    // **unless** monomial already present 'as is'
    if (!CandidateDec.begin()->first->tord) return *CandidateDec.begin();
    return *CandidateDec.rbegin();
  }

  // Case 2: Monomial is linear in all of the variables (multilinear)
  if (mon.gexp() == 1)
  {
    set_pSMon CandidateMon;
    for (auto&& mon2 : _SetMon)
    {
      if (!mon2.subseteq(mon)) continue;
#ifdef MC__SQUAD_CHECK
      assert(_SetMon.find(mon - mon2) == _SetMon.end());  // Covered by Case 1
#endif
      CandidateMon.insert(&mon2);
#ifdef MC__SQUAD_DEBUG_DECOMP
      std::cout << "Candidate: " << (mon - mon2).display(options.BASIS) << " = "
                << mon.display(options.BASIS) << " / "
                << mon2.display(options.BASIS) << std::endl;
#endif
    }
#ifdef MC__SQUAD_CHECK
    assert(!CandidateMon
                .empty());  // _SetMon comprises the participating variables
#endif

    // Case 2a: Use existing non-trivial monomial component in _SetMon
    if ((*CandidateMon.rbegin())->tord > 1)
    {
      t_SMon const* pmon2 = *CandidateMon.rbegin();
      t_SMon mon3(mon - *pmon2);
#ifdef MC__SQUAD_DEBUG_DECOMP
      std::cout << "Decomposed: " << mon.display(options.BASIS) << " = "
                << pmon2->display(options.BASIS) << " · "
                << mon3.display(options.BASIS) << std::endl;
#endif
      // Decompose mon3
      auto&& itmon3 = _subexpression(mon3);
      // return _reorder( std::make_pair( pmon2, &(*itmon3) ) );
      return std::make_pair(pmon2, &(*itmon3));
    }

    // Case 2b: Split monomial into two monomials of similar total order
    unsigned count = 0;
    t_SMon mon2;
    for (auto const& [ivar, iord] : mon.expr)
    {
#ifdef MC__SQUAD_CHECK
      assert(iord == 1);
#endif
      mon2 += t_SMon(ivar);
      if (++count >= mon.tord / 2 + mon.tord % 2) break;
    }
    t_SMon mon3(mon - mon2);
#ifdef MC__SQUAD_DEBUG_DECOMP
    std::cout << "Decomposed: " << mon.display(options.BASIS) << " = "
              << mon2.display(options.BASIS) << " · "
              << mon3.display(options.BASIS) << std::endl;
#endif
    // Decompose mon2 and mon3
    auto&& itmon2 = _subexpression(mon2);
    auto&& itmon3 = _subexpression(mon3);
    // return _reorder( std::make_pair( &(*itmon2), &(*itmon3) ) );
    return std::make_pair(&(*itmon2), &(*itmon3));
  }

  // Case 3: Monomial has partial order >1 in all of the variables w/ some odd
  // partial order
  if (mon.gcexp() % 2)
  {
    // if( mon.lexp() == 1 && mon.gexp() > 1  ){
    t_SMon mon2;
    for (auto&& [ivar, iord] : mon.expr)
      if (iord % 2) mon2 += t_SMon(ivar);
#ifdef MC__SQUAD_DEBUG_DECOMP
    std::cout << "Decomposed: " << mon.display(options.BASIS) << " = "
              << mon2.display(options.BASIS) << " · "
              << (mon - mon2).display(options.BASIS) << std::endl;
#endif
    t_SMon mon3(mon - mon2);
    // Decompose mon2 and mon3
#ifdef MC__SQUAD_DEBUG_DECOMP
    std::cout << "Decomposing: " << mon2.display(options.BASIS) << std::endl;
#endif
    auto&& itmon2 = _SetMon.find(mon2);
    if (itmon2 == _SetMon.end()) itmon2 = _subexpression(mon2);
#ifdef MC__SQUAD_DEBUG_DECOMP
    std::cout << "Decomposing: " << mon3.display(options.BASIS) << std::endl;
#endif
    auto&& itmon3 = _SetMon.find(mon3);
    if (itmon3 == _SetMon.end()) itmon3 = _subexpression(mon3);
    // return _reorder( std::make_pair( &(*itmon2), &(*itmon3) ) );
    return std::make_pair(&(*itmon2), &(*itmon3));
  }

  // Case 4: Monomial has even partial order in all of the variables
  t_SMon mon2 = mon / 2;
  // Decompose mon2
  auto&& itmon2 = _SetMon.find(mon2);
  if (itmon2 == _SetMon.end()) itmon2 = _subexpression(mon2);
  // return _reorder( std::make_pair( &(*itmon2), &(*itmon2) ) );
  return std::make_pair(&(*itmon2), &(*itmon2));
}

template <typename KEY, typename COMP>
inline typename SQuad<KEY, COMP>::set_SMon::iterator
SQuad<KEY, COMP>::_subexpression(t_SMon const& mon)
{
  // Monomial mon already in _SetMon - may happen for constant monomial and
  // variables
  auto itmon0 = _SetMon.find(mon);
  if (itmon0 != _SetMon.end())
  {
    // std::cerr << "SQuad::_subexpression: Existing monomial " <<
    // mon.display(options.BASIS) << std::endl;
    return itmon0;
  }

  // Perform further decomposition of monomial <a>mon</a>
  auto const& [plmon, prmon] = _decompose(mon);
#ifdef MC__SQUAD_CHECK
  assert(plmon && prmon);
#endif

  // Append new reduction constraint for <a>mon</a>
  unsigned ndxmat = _MatRed.size();
  _MatRed.push_back(map_SQuad());
  auto& mat = _MatRed.back();
#ifdef MC__SQUAD_DEBUG_DECOMP
  std::cerr << "SQuad::_subexpression, &mat = " << &mat << std::endl;
#endif
  auto itmon = _SetMon.insert(mon).first;
  map_SPoly mapmon;
  bool ins =
      _insert(mat, &(*itmon), -1.) && _insert(mat, mapmon, plmon, prmon, 1.);
#ifdef MC__SQUAD_CHECK
  assert(ins);
#endif
  // for( auto it=mapmon.crbegin(); it!=mapmon.crend(); ++it ){
  // auto const& [monlow,coeflow] = *it;
  for (; !mapmon.empty();)
  {
    // Local copy of next monomial, then erase
    auto const [monlow, coeflow] =
        options.ORDER == Options::INC ? *mapmon.cbegin() : *mapmon.crbegin();
    mapmon.erase(monlow);

    auto itmonlow = _subexpression(monlow);
    ins           = _insert(_MatRed[ndxmat], &(*itmonlow), coeflow);
#ifdef MC__SQUAD_CHECK
    assert(ins);
#endif
  }

  // Search for extra reduction constraints for <a>mon</a>
  if (options.REDUC) _reduction(*itmon);

  return itmon;
}

template <typename KEY, typename COMP>
inline void
SQuad<KEY, COMP>::_reduction(t_SMon const& mon)
{
  // Search for extra reduction constraints for <a>mon</a>
  // that don't add additional low-order monomials
  auto itmon  = _SetMon.find(mon);
  auto itmon2 = _SetMon.begin();
  for (++itmon2; itmon2 != _SetMon.end(); ++itmon2)
  {
    // Low-order terms generated by Chebyshev product
    auto&& prodmon12 = _prodmon(mon, *itmon2);
    bool monmis      = false;
    auto itprodmon12 = prodmon12.crbegin();
    // Check that all low-order terms are present -> OR INTRODUCE THEM?
    for (++itprodmon12; !monmis && itprodmon12 != prodmon12.crend();
         ++itprodmon12)
      if (_SetMon.find(*itprodmon12) == _SetMon.end())
        //_subexpression( *itprodmon12 );
        monmis = true;
    if (monmis) continue;

    // Find alternative decompositions
    t_SMon montot(mon + *itmon2);
    auto itmon3 = itmon2;
    for (++itmon3; itmon3 != _SetMon.end(); ++itmon3)
    {
      if (!itmon3->subseteq(montot)) continue;
      auto itmon4 = _SetMon.find(montot - *itmon3);

      // Prevent duplication
      switch (options.ORDER)
      {
        case Options::INC:
          if (itmon4 == _SetMon.end() || lt_SMon<COMP>()(*itmon4, *itmon3) ||
              itmon == itmon4)
            continue;
          break;
        case Options::DEC:
          if (itmon4 == _SetMon.end() || lt_SMon<COMP>()(*itmon3, *itmon4) ||
              itmon == itmon3)
            continue;
          break;
      }

      // Low-order terms generated by Chebyshev product
      auto&& prodmon34 = _prodmon(*itmon3, *itmon4);
      bool monmis      = false;
      auto itprodmon34 = prodmon34.crbegin();

      // Check that all low-order terms are present -> OR INTRODUCE THEM?
      for (++itprodmon34; !monmis && itprodmon34 != prodmon34.crend();
           ++itprodmon34)
        if (_SetMon.find(*itprodmon34) == _SetMon.end())
          //_subexpression( *itprodmon34 );
          monmis = true;
      if (monmis) continue;
#ifdef MC__SQUAD_DEBUG_REDUC
      std::cout << "Reduction: ";
      if (prodmon12.size() > 1) std::cout << prodmon12.size() << " · ";
      std::cout << mon.display(options.BASIS) << " · "
                << itmon2->display(options.BASIS);
      itprodmon12 = prodmon12.crbegin();
      for (++itprodmon12; itprodmon12 != prodmon12.crend(); ++itprodmon12)
        std::cout << " - "
                  << _SetMon.find(*itprodmon12)->display(options.BASIS);
      std::cout << " == ";
      if (prodmon34.size() > 1) std::cout << prodmon34.size() << " · ";
      std::cout << itmon3->display(options.BASIS) << " · "
                << itmon4->display(options.BASIS);
      itprodmon34 = prodmon34.crbegin();
      for (++itprodmon34; itprodmon34 != prodmon34.crend(); ++itprodmon34)
        std::cout << " - "
                  << _SetMon.find(*itprodmon34)->display(options.BASIS);
      std::cout << std::endl;
#endif

      // Populate reduction constraint
      _MatRed.push_back(map_SQuad());
      auto& mat = _MatRed.back();
      // Insert product terms
      bool ins = _insert(mat, &mon, &(*itmon2), -(double)prodmon12.size()) &&
                 _insert(mat, &(*itmon3), &(*itmon4), (double)prodmon34.size());
#ifdef MC__SQUAD_CHECK
      assert(ins);
#endif
      // Insert low-order terms
      itprodmon12 = prodmon12.crbegin();
      for (++itprodmon12; itprodmon12 != prodmon12.crend(); ++itprodmon12)
      {
        ins = _insert(mat, &(*_SetMon.find(*itprodmon12)), 1.);
#ifdef MC__SQUAD_CHECK
        assert(ins);
#endif
      }
      itprodmon34 = prodmon34.crbegin();
      for (++itprodmon34; itprodmon34 != prodmon34.crend(); ++itprodmon34)
      {
        ins = _insert(mat, &(*_SetMon.find(*itprodmon34)), -1.,
                      true);  // Element removed if already present
#ifdef MC__SQUAD_CHECK
        assert(ins);
#endif
      }
    }
  }
}

template <typename KEY, typename COMP>
inline void
SQuad<KEY, COMP>::_reset()
{
  _SetMon.clear();
  _MatFct.clear();
  _ParFct.clear();
  _MatRed.clear();
  _MatPSD.clear();
}

template <typename KEY, typename COMP>
inline void
SQuad<KEY, COMP>::_copy(SQuad<KEY, COMP> const& other)
{
  _SetMon = other._SetMon;
  _ActMon = other._ActMon;
  _SetPar = other._SetPar;
  _ParFct = other._ParFct;
  auto remap =
      [&](std::vector<map_SQuad> const& src, std::vector<map_SQuad>& dst)
  {
    dst.clear();
    dst.reserve(src.size());
    for (auto const& mat : src)
    {
      map_SQuad newmat;
      for (auto const& [key, coef] : mat)
      {
        auto it1 = _SetMon.find(*key.first), it2 = _SetMon.find(*key.second);
        assert(it1 != _SetMon.end() && it2 != _SetMon.end());
        newmat.insert(std::make_pair(std::make_pair(&*it1, &*it2), coef));
      }
      dst.push_back(std::move(newmat));
    }
  };
  remap(other._MatFct, _MatFct);
  remap(other._MatRed, _MatRed);
  remap(other._MatPSD, _MatPSD);
}

}  // namespace mc

#endif
