#!/usr/bin/env python
# coding: utf-8

# # Creating, Differentiating, and Evaluating Expression Trees
# 
# Expression trees, also known as factorable functions, can be represented using __directed acyclic graphs (DAGs)__, whose nodes are subexpressions and whose directed edges are computational flows ([Schichl & Neumaier, 2005](http://dx.doi.org/10.1007/s10898-005-0937-x)). A key advantage of DAGs is that they can handle common subexpressions shared by several functions effectively.
# 
# An implementation of DAGs for factorable functions is provided through MC++. Capability includes __DAG evaluation__ in a range of arithmetics supported by MC++, including interval ranges, McCormick relaxations, Taylor and Chebyshev models, spectral bounds, interval superposition models, and polyhedral relaxations. Other capability includes their symbolic manipulation, including __automatic differentiation__. PyMC provides a python interface to these classes.

# ## Defining an Expression Tree in PyMC

# Suppose we want to construct a DAG for the factorable function ${\bf f}:\mathbb{R}^4\to\mathbb{R}^2$ defined by
# 
# $${\bf f}(x_0,x_1,x_2,x_3) = \left(\begin{array}{c} x_2x_3-x_0\\ x_0\sqrt{\exp(x_2x_3)+1}+x_1\end{array}\right)$$
# 
# We start by importing the PyMC library:

# In[1]:


import pymcpp


# An environment `FFGraph` is first defined for recording the DAG of the function:

# In[2]:


DAG = pymcpp.FFGraph()


# All four variables participating in the function are then defined in the DAG environment using the type `FFVar`:

# In[3]:


NX = 4
X = []
for i in range(NX):
    X.append( pymcpp.FFVar(DAG,"X"+str(i)) )

And the function is defined as:
# In[4]:


F = [ X[2]*X[3]-X[0], X[0]*pymcpp.sqrt(pymcpp.exp(X[2]*X[3])+1)+X[1] ]


# The entire DAG so far can be displayed as follows:

# In[5]:


print(DAG)


# Observe that 9 auxiliary variables $z_0,\ldots,z_8$ have been created in the DAG, which correspond to the various unary and binary operations in the factorable function expression, as well as the (integer or real) participating constants. Also note that the common sub-expression $x_2x_3$ is detected here; that is, the intermediate $z_0$ is reused to obtain both subsequent auxiliary variables $z_1$ and $z_2$.
# 
# Subgraphs of the DAG corresponding to selected dependent variables can be generated and displayed:

# In[6]:


F[0].set("F0")
F[1].set("F1")
sgF = DAG.subgraph( F )
DAG.output( sgF, " F" )


# One-line string expressions can also be generated for DAG variables using the `str` field:

# In[7]:


print( F[0], " = ", F[0].str() )
print( F[1], " = ", F[1].str() )


# Subgraphs may also be depicted using [Graphviz](http://www.graphviz.org/). For instance, the dot file `F.dot` for the function dependents `F` can be generated as follows:

# In[8]:


DAG.dot_script( F, "F.dot" )


# Such dot files may be converted into image files using [PyGraphviz](https://pygraphviz.github.io/documentation/stable/index.html):

# In[9]:


import graphviz as pgv
from pathlib import Path
F_text = Path("F.dot").read_text()
src = pgv.Source(F_text)
src.render("F", format="png", cleanup=True)

from IPython.display import Image
fig = Image(filename=('F.png'))
fig


# ## Differentiating an Expression Tree in PyMC

# Symbolic differentiation in PyMC implements both the forward and reverse modes of automatic differentiation, available through the methods `fdiff` and `bdiff`, respectively. Derivatives are provided in sparse format (triplet of row indices, column indices and derivative entries in lists).

# ### Sparse Derivatives

# For instance, sparse derivatives of the two-component function $f$ with respect to the four variables $x_0,\ldots,x_3$ using the reverse mode are computed as:

# In[10]:


[Row,Col,dFdX] = DAG.bdiff( F, X )
print( Row, Col, dFdX )


# A subgraph of the derivative $\displaystyle\frac{\partial f_1}{\partial x_0} = \sqrt{\exp(x_2x_3)+1}$ is given by: 

# In[11]:


print( dFdX[3], " = ", dFdX[3].str() )
DAG.output( [dFdX[3]], " dF1/dX0" )


# Differentiation can be chained to compute second- and higher-order derivatives. For instance, the second-order derivatives (Hessian) of $f_1$ with respect to $x_0,\ldots,x_3$ using a combination of reverse and forward differentiation are obtained as:

# In[12]:


[Row1,Col1,dF1dX]   = DAG.bdiff( [F[1]], X )
[Row2,Col2,d2F1dX2] = DAG.fdiff( dF1dX, X )
print( [Col1[i] for i in Row2], Col2, d2F1dX2 )


# Subgraph of the second-order derivatives $\displaystyle\frac{\partial^2 f_1}{\partial x_2\partial x_0} = \displaystyle\frac{\partial^2 f_1}{\partial x_0\partial x_2} = \frac{x_3\exp(x_2x_3)}{2\sqrt{\exp(x_2x_3)+1}}$ are given by: 

# In[13]:


print( d2F1dX2[0], " = ", d2F1dX2[0].str() )
print( d2F1dX2[2], " = ", d2F1dX2[2].str() )


# Notice, in particular, how the subgraphs of the $\displaystyle\frac{\partial^2 f_1}{\partial x_2\partial x_0}$ and $\displaystyle\frac{\partial^2 f_1}{\partial x_0\partial x_2}$ are different but yield two equivalent representations of the same expression.

# ### Directional Derivatives

# Similarly, directional derivatives of the function $f_1$ with respect to $(x_0,\ldots,x_3)$ in a direction $(d_0,\ldots,d_4)$ are computed using the forward mode as:

# In[14]:


D = []
for i in range(NX):
    D.append( pymcpp.FFVar(DAG,"D"+str(i)) )
[Row,Col,dF1dX_D] = DAG.fdiff( [F[1]], X, D )


# A subgraph of the directional derivative $\displaystyle\frac{\partial f_1}{\partial x}\cdot d = \sum_i \frac{\partial f_1}{\partial x_i} d_i$ is given by:

# In[15]:


print( "dF1/dX·D = ", dF1dX_D[0].str() )


# Finally, directional derivatives of the two-component function $f$ with respect to $x_0$ in a direction $(d_0,d_1)$ are computed using the reverse mode as:

# In[16]:


[Row,Col,D_dFdX0] = DAG.bdiff( F, [D[0],D[1]], [X[0]] )


# A subgraph of the directional derivative $d\cdot \displaystyle\frac{\partial f}{\partial x_0} = \sum_i d_i\frac{\partial f_i}{\partial x_0}$ is given by:

# In[17]:


print( "D·dF/dX0 = ", D_dFdX0[0].str() )


# ## Evaluating an Expression Tree in PyMC

# One of the main benefits of defining expression trees in pyMC is of course the ability to evaluate a DAG in various arithmetics.
# 
# For instance, the values of $(f_0,f_1)$ and $\displaystyle\frac{\partial^2 f_1}{\partial x_2\partial x_0}$ at $(x_0,x_1,x_2,x_3)=(1,0.5,-1,2)$ are computed as:

# In[18]:


DF = DAG.eval( F, X, [1,0.5,-1,2] )
print(DF)

Dd2F1dX0dX2 = DAG.eval( [d2F1dX2[2]], X, [1,0.5,-1,2] )
print(Dd2F1dX0dX2)


# Instead, if one whishes to compute bounds on the range of $(f_0,f_1)$ and $\displaystyle\frac{\partial^2 f_1}{\partial x_2\partial x_0}$ for $(x_0,x_1,x_2,x_3)\in [0.9,1.1]\times[0.4,0.6]\times[-0.5,1.5]\times[1.8,2.3]$, the DAGs can be evaluated in interval arithmetic:

# In[19]:


IX = [pymcpp.Interval(0.9,1.1),pymcpp.Interval(0.4,0.6),pymcpp.Interval(-1.5,-0.5),pymcpp.Interval(1.8,2.3)]

IF = DAG.eval( F, X, IX )
print(IF)

Id2F1dX0dX2 = DAG.eval( [d2F1dX2[2]], X, IX )
print(Id2F1dX0dX2)


# pyMC also has built-in capability for evaluation a DAG at multiple points. For a great many points, these evaluations may be performed in parallel by dispatching on multiple threads (vectorization). The maximal number of threads is controlled by the option `MAXTHREAD` of a DAG.
# 
# 

# In[20]:


from scipy.stats import qmc
sampler = qmc.Sobol(d=NX, scramble=False)
samX = sampler.random_base2(m=20) # 2^20~10^6 evaluations 
#print(samX.tolist())

DAG.options.MAXTHREAD = 1
samF = DAG.veval( F, X, samX.tolist(), walltime=True )
#print(samF)

DAG.options.MAXTHREAD = 2
samF = DAG.veval( F, X, samX.tolist(), walltime=True )

DAG.options.MAXTHREAD = 3
samF = DAG.veval( F, X, samX.tolist(), walltime=True )

DAG.options.MAXTHREAD = 0 # all available threads
samF = DAG.veval( F, X, samX.tolist(), walltime=True )


# In[21]:


import numpy as np
import time

start = time.time()
samF = [ samX[:,2]*samX[:,3]-samX[:,0], samX[:,0]*np.sqrt(np.exp(samX[:,2]*samX[:,3])+1)+samX[:,1] ]
end = time.time()
print("eval walltime with numpy: ", end - start)


# In[ ]:




