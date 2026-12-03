#ifndef MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_WICKSYMMETRY_HPP
#define MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_WICKSYMMETRY_HPP
/**
 * @file WickSymmetry.hpp
 * @brief Defines symmetries for Wick operators.
 */

#include "OperatorType.hpp"
#include "WickOperator.hpp"

#include <vector>

namespace mrock::symbolic_operators {

/**
 * @class WickSymmetry
 * @brief An abstract base class for Wick symmetries.
 *
 * There may be some symmetries that simplify your results, e.g., \f$ \langle O^\dagger \rangle = \langle O \rangle \f$.
 * These symmetries can be implemented by inheriting from the \c WickSymmetry class
 * and defining the member function \c virtual \c void \c apply_to(std::vector<WickOperator>& \c operators) \c const.
 * Then create a \c std::vector<std::unique_ptr<WickSymmetry>> \c symmetries
 * and make use of polymorphism by calling \c WickTermCollector::clean_up(wicks,symmetries).
 * There are the following predefined symmetry operations:
 *
 * \b SpinSymmetry \n
 * Changes all spins of the operators in \c term to \f$ \uparrow \f$.
 *
 * \b InversionSymmetry \n
 * Flips the momenta in such a way, that the first momentum in a term is always positive, i.e.,
 * \f$ -k+l \f$ is changed to \f$ k-l\f$ while \f$ k-l\f$ would stay unmodified.
 *
 * \b PhaseSymmetry \n
 * Takes a list of \c OperatorType as template arguments.
 * Removes any dagger from all operators with a type from the list.
 * Example:
 * \c PhaseSymmetry<OperatorType::SC, OperatorType::CDW> removes the dagger from \c OperatorType::SC and
 * \c OperatorType::CDW operators.
 *
 * @sa SpinSymmetry, InversionSymmetry, PhaseSymmetry
 */
struct WickSymmetry {
    /**
     * @brief Applies the symmetry to a Wick term.
     *
     * @param operator_vector The vector of Wick operators to apply the symmetry to.
     */
    virtual void apply_to(std::vector<WickOperator>& operator_vector) const = 0;

    /**
     * @brief Virtual destructor for WickSymmetry.
     */
    virtual ~WickSymmetry() = default;
};

/**
 * @class SpinSymmetry
 * @brief A symmetry where expectation values for spin up and down are the same.
 */
struct SpinSymmetry : public WickSymmetry {
    /**
     * @brief Applies the spin symmetry to a Wick term.
     *
     * @param operator_vector The vector of Wick operators to apply the symmetry to.
     */
    void apply_to(std::vector<WickOperator>& operator_vector) const override;
};

/**
 * @class InversionSymmetry
 * @brief A symmetry where expectation values for k and -k are the same.
 */
struct InversionSymmetry : public WickSymmetry {
    /**
     * @brief Applies the inversion symmetry to a Wick term.
     *
     * @param operator_vector The vector of Wick operators to apply the symmetry to.
     */
    void apply_to(std::vector<WickOperator>& operator_vector) const override;
};

/**
 * @class PhaseSymmetry
 * @brief A symmetry imposing \f$\langle O^\dagger\rangle = \langle O\rangle\f$ for selected operator types.
 *
 * @tparam operators The operator types to which the symmetry applies.
 */
template <OperatorType... operators>
struct PhaseSymmetry : public WickSymmetry {
    /**
     * @brief Applies the phase symmetry to a Wick term.
     *
     * @param operator_vector The vector of Wick operators to apply the symmetry to.
     */
    void apply_to(std::vector<WickOperator>& operator_vector) const override {
        for (auto& op : operator_vector) {
            auto equals_op = [&op](OperatorType comp) { return op.type == comp; };
            if ((equals_op(operators) || ...)) {
                op.is_daggered = false;
            }
        }
    };
};

}  // namespace mrock::symbolic_operators
#endif  // MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_WICKSYMMETRY_HPP
