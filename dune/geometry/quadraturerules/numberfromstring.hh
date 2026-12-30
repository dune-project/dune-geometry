// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception

#ifndef DUNE_GEOMETRY_QUADRATURERULES_NUMBERFROMSTRING_HH
#define DUNE_GEOMETRY_QUADRATURERULES_NUMBERFROMSTRING_HH

#include <type_traits>

//! expand the number to a double value, a long double value and a string
#define DUNE_NUMBER_FROM_STRING(type,value) \
  Dune::Impl::numberFromString< type >(value, value ## L, #value)

namespace Dune::Impl {

/**
 * \brief Construct the number type `ct` from a floating-point literal
 *
 * Types constructible from a character sequence, e.g. multi-precision types,
 * are constructed from the string representation, so that all digits are used.
 * `long double` is initialized from the `long double` literal; all other types
 * from the `double` literal.
 */
template<typename ct>
ct numberFromString([[maybe_unused]] double value,
                    [[maybe_unused]] long double lvalue,
                    [[maybe_unused]] const char* str)
{
  if constexpr(std::is_same_v<ct,long double>)
    return lvalue;
  else if constexpr(std::is_constructible_v<ct,const char*>)
    return ct{str};
  else
    return value;
}

} // end namespace Dune::Impl

#endif // DUNE_GEOMETRY_QUADRATURERULES_NUMBERFROMSTRING_HH
