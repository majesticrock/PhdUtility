#pragma once

#include "WickOrderedTerm.hpp"

#include <mrock/symbolic_operators/AbstractCollector.hpp>
#include <mrock/symbolic_operators/Term.hpp>
#include <mrock/symbolic_operators/TermCollector.hpp>
#include <mrock/symbolic_operators/WickOperatorTemplate.hpp>
#include <mrock/symbolic_operators/WickSymmetry.hpp>
#include <mrock/symbolic_operators/detail/vector_macro.hpp>

#include <memory>
#include <ostream>
#include <vector>

namespace mrock::symbolic_operators::experimental {

// Represents multiple Wick-ordered (or normal-ordered) terms; for instance
// :n_k n_l: + <n_k> :n_l: + <n_l> :n_k: + <n_k><n_l>
struct WickOrderedCollector : public mrock::symbolic_operators::AbstractCollector<WickOrderedTerm> {
    MROCK_FORWARD_CONSTRUCTORS(WickOrderedCollector, mrock::symbolic_operators::AbstractCollector<WickOrderedTerm>)

    MROCK_FORWARD_ASSIGNMENT(WickOrderedCollector, terms)

    /**
     * @brief Takes the Hermitian conjugate of the current expression in place
     *
     * @return A reference to \c *this after the Hermitian conjugation
     */
    WickOrderedCollector& hermitian_conjugate_inplace() noexcept;

    /**
     * @brief Takes the Hermitian conjugate of the current expression in a copy
     *
     * @return A copy of \c *this after the Hermitian conjugation
     */
    WickOrderedCollector hermitian_conjugate() const noexcept;

    /** @brief Sorts terms using the \c WickOrderedTerm ordering. */
    void sort();

    /** @brief Appends the terms from \c other to this collector without combining duplicates. */
    WickOrderedCollector& operator+=(const WickOrderedCollector& other);

    /** @brief Appends negated copies of the terms in \c other to this collector. */
    WickOrderedCollector& operator-=(const WickOrderedCollector& other);
};

/**
 * @brief Decomposes a Term into WickOrderedTerm objects using the provided WickOperatorTemplates.
 *
 * @param term The Term to decompose.
 * @param templates The vector of WickOperatorTemplate objects to use for decomposition.
 * @param clean_up If true, cleans and combines the generated Wick-ordered terms.
 * @return WickOrderedCollector The collector containing the resulting WickOrderedTerm objects.
 */
WickOrderedCollector wick_decompose(const Term& term,
                                    const std::vector<WickOperatorTemplate>& templates,
                                    const bool clean_up = false);

/**
 * @brief Decomposes every term in a collector using the provided Wick-operator templates.
 *
 * @param terms The terms to decompose.
 * @param templates The templates used to find contractions.
 * @param clean_up If true, cleans and combines the generated Wick-ordered terms.
 * @return The resulting Wick-ordered terms.
 */
WickOrderedCollector wick_decompose(const TermCollector& terms,
                                    const std::vector<WickOperatorTemplate>& templates,
                                    const bool clean_up = false);

/**
 * @brief Multiplies two Wick-ordered terms and includes contractions between them.
 * @param lhs The left-hand term.
 * @param rhs The right-hand term.
 * @param templates The Wick-operator templates used for contractions.
 * @return The terms in the product.
 */
WickOrderedCollector multiply(const WickOrderedTerm& lhs,
                              const WickOrderedTerm& rhs,
                              std::vector<WickOperatorTemplate> templates);

/**
 * @brief Computes the commutator of two Wick-ordered terms.
 * @param lhs The left-hand term.
 * @param rhs The right-hand term.
 * @param templates The Wick-operator templates used for contractions.
 * @return The terms in \f$[\mathrm{lhs},\mathrm{rhs}]\f$.
 */
WickOrderedCollector commutator(const WickOrderedTerm& lhs,
                                const WickOrderedTerm& rhs,
                                std::vector<WickOperatorTemplate> templates);

/**
 * @brief Computes the commutator of two Wick-ordered term collectors.
 * @param lhs The left-hand collector.
 * @param rhs The right-hand collector.
 * @param templates The Wick-operator templates used for contractions.
 * @return The terms in \f$[\mathrm{lhs},\mathrm{rhs}]\f$.
 */
WickOrderedCollector commutator(const WickOrderedCollector& lhs,
                                const WickOrderedCollector& rhs,
                                std::vector<WickOperatorTemplate> templates);

/**
 * @brief Resolves deltas, applies symmetries, orders Wick expressions, removes invalid terms, and combines duplicates.
 * @param terms The terms to clean.
 * @param symmetries Symmetries to apply to expectation-value operators.
 */
void clean_wick_ordered_terms(
    WickOrderedCollector& terms,
    const std::vector<std::unique_ptr<WickSymmetry>>& symmetries = std::vector<std::unique_ptr<WickSymmetry>>{});

/**
 * @brief Writes the collected Wick-ordered terms to a stream.
 * @param os The output stream.
 * @param terms The terms to write.
 * @return The output stream.
 */
std::ostream& operator<<(std::ostream& os, const WickOrderedCollector& terms);

/** @brief Adds two Wick-ordered collectors. */
WickOrderedCollector operator+(WickOrderedCollector lhs, const WickOrderedCollector& rhs);

/** @brief Subtracts one Wick-ordered collector from another. */
WickOrderedCollector operator-(WickOrderedCollector lhs, const WickOrderedCollector& rhs);

}  // namespace mrock::symbolic_operators::experimental