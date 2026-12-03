#pragma once
#include "WickOrderedExpression.hpp"

#include <mrock/symbolic_operators/AbstractTerm.hpp>
#include <mrock/symbolic_operators/Operator.hpp>
#include <mrock/symbolic_operators/Term.hpp>
#include <mrock/symbolic_operators/WickOperator.hpp>
#include <mrock/symbolic_operators/WickOperatorTemplate.hpp>
#include <mrock/symbolic_operators/WickTerm.hpp>

#include <compare>
#include <ostream>
#include <vector>

namespace mrock::symbolic_operators::experimental {

// Represents a Wick-ordered (or normal-ordered) Term, including the appropriate expectation values if
// the ordering procedure is not done with respect to the vacuum state, e.g.,
// <n_k> :n_l:
class WickOrderedTerm : public AbstractTerm<WickOperator> {
public:
    void for_each_momentum_except_deltas(const std::function<void(Momentum&)>& f) override;

    void for_each_index_except_deltas(const std::function<void(IndexWrapper&)>& f) override;

    WickOrderedExpression wick_expression;  ///< The Wick ordered expression associated with the term.

    /**
     * @brief Default constructor for WickOrderedTerm.
     */
    WickOrderedTerm() = default;

    /**
     * @brief Constructs a WickOrderedTerm object using the coefficients, sums, etc provided from a base Term
     *
     * @param base The base Term object.
     */
    WickOrderedTerm(const Term& base);

    /**
     * @brief Constructs a WickOrderedTerm object using the coefficients, sums, etc provided from a base WickTerm
     *
     * @param base The base WickTerm object.
     */
    WickOrderedTerm(const WickTerm& base);

    /**
     * @brief Constructs a WickOrderedTerm from its term data, Wick expression, and expectation values.
     *
     * @param _multiplicity The _multiplicity of the term
     * @param _coefficient The coefficient
     * @param _sums The sums
     * @param _wick_operator_string The ordered operators inside the Wick-ordering delimiters.
     * @param _expectation_values The Wick expectation-value operators, e.g. \f$\langle cc\rangle\f$.
     */
    WickOrderedTerm(const IntFractional& _multiplicity,
                    const Coefficient& _coefficient,
                    const SumContainer& _sums,
                    const std::vector<Operator>& _wick_operator_string,
                    const std::vector<WickOperator>& _expectation_values);

    /**
     * @brief Constructs a WickOrderedTerm object using the coefficients, sums, etc provided from a base
     * WickOrderedTerm, while ignoring the Wick expression of the base term.
     *
     * @param base The source term; its \c wick_expression is not copied.
     */
    static WickOrderedTerm from_wick_term_skip_wick_expression(const WickOrderedTerm& base);

    /**
     * @brief Converts this object to a regular Term.
     *
     * The Wick expression becomes the term's operator sequence, and each expectation-value operator becomes a
     * coefficient whose name is formed using \c base.
     *
     * @param base Prefix used when naming coefficients created from expectation values.
     * @return The resulting Term.
     */
    Term to_term(const std::string& base) const;

    /**
     * @brief Moves all creation operators in the Wick expression to the left of the annihilation operators.
     *
     * Tracks fermionic sign changes. All operators in the expression must be fermions; no additional terms are
     * generated. Returns false if the expression contains identical creation or annihilation operators.
     *
     * @return true if the reordering succeeds, or false if identical fermionic operators make the expression vanish.
     */
    bool creation_operators_to_the_left();

    /**
     * @brief Adds a template result's operator and index deltas to the term and multiplies its multiplicity by the
     * result factor.
     *
     * @param result The TemplateResult::SingleResult to include.
     */
    void include_template_result(const TemplateResult::SingleResult& result);

    /**
     * @brief Resolves the momentum and index deltas in the term.
     * @return true if the deltas are consistent and resolved; false if they make the term vanish.
     */
    bool resolve_deltas();

    /**
     * @brief Removes zero-valued contributions from momenta in the term and its Wick expression.
     */
    void discard_zero_momenta();

    /**
     * @brief Sorts expectation-value operators and the momentum and spin summation indices.
     */
    void sort();

    /**
     * @brief Returns true if the Wick expression is empty.
     *
     * @return true if the term has no operators in its Wick expression.
     */
    bool is_identity() const noexcept;

    /**
     * @brief Returns true if the Wick expression contains exactly two operators.
     *
     * @return true if the Wick expression is bilinear.
     */
    bool is_bilinear() const noexcept;

    /**
     * @brief Returns true if the Wick expression contains exactly four operators.
     *
     * @return true if the term is quartic
     */
    bool is_quartic() const noexcept;

    /**
     * @brief Takes the Hermitian conjugate of the current expression in place
     *
     * @return A reference to \c *this after the Hermitian conjugation
     */
    WickOrderedTerm& hermitian_conjugate_inplace() noexcept;

    /**
     * @brief Takes the Hermitian conjugate of the current expression in a copy
     *
     * @return A copy of \c *this after the Hermitian conjugation
     */
    WickOrderedTerm hermitian_conjugate() const noexcept;

    std::strong_ordering operator<=>(const WickOrderedTerm& other) const;

    bool operator==(const WickOrderedTerm& other) const;
};

/**
 * @brief Overloads the output stream operator for WickOrderedTerm.
 *
 * @param os The output stream.
 * @param term The WickOrderedTerm to output.
 * @return The output stream.
 */
std::ostream& operator<<(std::ostream& os, const WickOrderedTerm& term);

}  // namespace mrock::symbolic_operators::experimental