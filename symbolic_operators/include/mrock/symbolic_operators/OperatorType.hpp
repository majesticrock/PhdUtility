#ifndef MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_OPERATORTYPE_HPP
#define MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_OPERATORTYPE_HPP
/**
 * @file OperatorType.hpp
 * @brief Defines the OperatorType enum and related functions for symbolic operators.
 */

#include <iostream>
#include <map>
#include <string>

namespace mrock::symbolic_operators {
/**
 * @enum Index
 * @brief Enumeration of Wick expectation-value operator types.
 *
 * The indices include:
 * - Number: \f$\langle n \rangle\f$ (0).
 * - CDW: \f$\langle c^\dagger_{k+Q} c_k\rangle\f$ (1).
 * - SC: \f$\langle c_{-k,\downarrow} c_{k,\uparrow}\rangle\f$ (2).
 * - Eta: \f$\langle c_{-k-Q,\downarrow} c_{k,\uparrow}\rangle\f$ (3).
 * - HoleNumber: \f$\langle c c^\dagger\rangle = 1 - \langle n\rangle\f$ (254).
 * - Undefined: Represents an undefined type (255).
 */
enum class OperatorType { Number = 0, CDW, SC, Eta, HoleNumber = 254, Undefined = 255 };

/**
 * @brief Checks whether a given \c OperatorType is a pair creation or annihilation operators
 *
 * @param type The \c OperatorType to check
 * @return \c true if \c type is either \c SC or \c Eta and \c false otherwise
 */
constexpr bool is_bcs_like(OperatorType type) {
    return (type == OperatorType::SC || type == OperatorType::Eta);
}

/**
 * @var string_to_wick
 * @brief A map that associates string representations with their corresponding Wick operators values.
 */
inline const std::map<std::string, OperatorType> string_to_wick = {{"n", OperatorType::Number},
                                                                   {"g", OperatorType::CDW},
                                                                   {"f", OperatorType::SC},
                                                                   {"\\eta", OperatorType::Eta},
                                                                   {"h", OperatorType::HoleNumber}};

/**
 * @var wick_to_string
 * @brief The inverse of string_to_wick.
 */
inline const std::map<OperatorType, std::string> wick_to_string = {{OperatorType::Number, "n"},
                                                                   {OperatorType::CDW, "g"},
                                                                   {OperatorType::SC, "f"},
                                                                   {OperatorType::Eta, "\\eta"},
                                                                   {OperatorType::HoleNumber, "h"}};

/**
 * @brief Writes an OperatorType using its Wick-operator notation.
 *
 * @param os The output stream.
 * @param op The OperatorType to insert into the stream.
 * @return The output stream.
 */
std::ostream& operator<<(std::ostream& os, const OperatorType op);
}  // namespace mrock::symbolic_operators
#endif  // MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_OPERATORTYPE_HPP
