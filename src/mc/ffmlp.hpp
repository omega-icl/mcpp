// Copyright (C) Benoit Chachuat, Imperial College London.
// All Rights Reserved.
// This code is published under the EPL-2.0 with GPL-2.0-or-later as a Secondary License; see the LICENSE file.
// SPDX-License-Identifier: EPL-2.0 OR GPL-2.0-or-later

#ifndef MC__FFMLP_HPP
#define MC__FFMLP_HPP

// Deprecated header, kept for one version: the multilayer perceptron mc::MLP
// is now mc::ANN (ann.hpp), and the operations mc::FFMLP, mc::FFGradMLP,
// mc::FFTanMLP and mc::FFAdjMLP are mc::FFANN, mc::FFGradANN, mc::FFTanANN
// and mc::FFAdjANN. The former names below are aliases of the new ones --
// but for mc::FFMLP, a class derived from mc::FFANN that keeps the accessor
// pMLP() of the former class: the network of an operation is now map().

#include "ann.hpp"

namespace mc
{

template <typename T = mc::Interval>
using MLP [[deprecated("mc::MLP is now mc::ANN, in ann.hpp")]] = ANN<T>;
template <typename T = mc::Interval>
class [[deprecated("mc::FFMLP is now mc::FFANN, in ann.hpp")]] FFMLP
    : public FFANN<T>
{
 public:
  using FFANN<T>::FFANN;
  //! @brief Pointer to the network of the DAG, null before any insertion
  [[deprecated("use map(), which returns a reference")]] ANN<T>*
  pMLP() const
  {
    return this->_ptrObj;
  }
};
template <typename T = mc::Interval>
using FFGradMLP
    [[deprecated("mc::FFGradMLP is now mc::FFGradANN, in ann.hpp")]] =
        FFGradANN<T>;
template <typename T = mc::Interval>
using FFTanMLP [[deprecated("mc::FFTanMLP is now mc::FFTanANN, in ann.hpp")]] =
    FFTanANN<T>;
template <typename T = mc::Interval>
using FFAdjMLP [[deprecated("mc::FFAdjMLP is now mc::FFAdjANN, in ann.hpp")]] =
    FFAdjANN<T>;

}  // end namespace mc

#endif
