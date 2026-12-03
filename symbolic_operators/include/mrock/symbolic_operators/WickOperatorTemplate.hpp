#ifndef MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_WICKOPERATORTEMPLATE_HPP
#define MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_WICKOPERATORTEMPLATE_HPP
/**
 * @file WickOperatorTemplate.hpp
 * @brief Defines templates that map pairs of normal operators to Wick expectation-value operators.
 */

#include "IndexWrapper.hpp"
#include "KroneckerDelta.hpp"
#include "Momentum.hpp"
#include "Operator.hpp"
#include "OperatorType.hpp"
#include "WickOperator.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace mrock::symbolic_operators {

/**
 * @struct IndexComparison
 * @brief Describes the index constraints for a Wick-operator template.
 *
 * For example, \f$\langle n_k\rangle\f$ requires matching spin indices, while
 * \f$\langle f_k\rangle\f$ fixes the two spins to opposite values.
 */
struct IndexComparison {
    bool any_identical;                  ///< If true, the corresponding indices must match.
    Index base{Index::UndefinedIndex};   ///< The base index.
    Index other{Index::UndefinedIndex};  ///< The other index.
};

/**
 * @brief Convenience definition of an \c IndexComparison for pair creation/annihilation operators.
 *
 * The pair annihilation operator is defined as \f$f_k := c_{-k,\downarrow}c_{k,\uparrow}\f$.
 * The base operator is the second one in the expression, so its index is specified first. */
inline constexpr IndexComparison SC_Comparison{
    false,          /* The indices (here only spins), must be fixed */
    Index::SpinUp,  /* The base index must be SpinUp */
    Index::SpinDown /* The other index must be SpinDown */
};
/**
 * @brief Convenience definition of an \c IndexComparison for number-like operators.
 */
inline constexpr IndexComparison Num_Comparison{
    true /* The indices (here: spins) of both operators must be equal, but no other restriction is placed */
};
/**
 * @struct TemplateResult
 * @brief A structure for storing the result of a template operation.
 */
struct TemplateResult {
    /**
     * @struct SingleResult
     * @brief A structure for storing a single result.
     */
    struct SingleResult {
        int factor{};                                     ///< The factor of the result.
        WickOperator op;                                  ///< The Wick operator.
        std::vector<KroneckerDelta<Index>> index_deltas;  ///< The index deltas.

        /**
         * @brief Clears KroneckerDelta objects that are one, i.e., delta_{a,a} = 1
         */
        inline void clear_delta_equals_one();

        /**
         * @brief Checks if the result contains an impossible delta, e.g., delta_{down,up}
         *
         * @return true if the result contains an impossible delta and false otherwise.
         */
        inline bool contains_impossible_delta() const;
    };

    std::vector<SingleResult> results;        ///< The vector of single results.
    KroneckerDelta<Momentum> momentum_delta;  ///< The momentum delta.

    /**
     * @brief Default constructor for TemplateResult.
     */
    TemplateResult() = default;

    /**
     * @brief Constructs a TemplateResult object.
     *
     * @param initial_size The initial size of the results vector.
     * @param operator_type The type of the operator.
     * @param base_momentum The base momentum.
     */
    TemplateResult(std::size_t initial_size, OperatorType operator_type, const Momentum& base_momentum);

    /**
     * @brief Creates a null TemplateResult.
     *
     * @return TemplateResult A null TemplateResult.
     */
    inline static TemplateResult null_result() { return {}; }

    /**
     * @brief Applies an operation on a range of results.
     *
     * @tparam UnaryOperation The type of the operation.
     * @param operation The operation to apply.
     * @param begin The beginning of the range.
     * @param n The number of elements in the range.
     */
    template <class UnaryOperation>
    void operation_on_range(const UnaryOperation& operation, std::size_t begin, std::size_t n) {
        for (std::size_t i = begin; i < begin + n; ++i) {
            operation(results[i]);
        }
    }

    /**
     * @brief Applies an operation on each result.
     *
     * @tparam UnaryOperation The type of the operation.
     * @param operation The operation to apply.
     */
    template <class UnaryOperation>
    void operation_on_each(const UnaryOperation& operation) {
        for (auto& res : results) {
            operation(res);
        }
    }

    /**
     * @brief Adds an index delta to a range of results.
     *
     * @param index The index delta to add.
     * @param begin The beginning of the range.
     * @param n The number of elements in the range.
     */
    inline void add_index_delta_range(const KroneckerDelta<Index>& index, std::size_t begin, std::size_t n);

    /**
     * @brief Adds an index delta to each result.
     *
     * @param index The index delta to add.
     */
    inline void add_index_delta(const KroneckerDelta<Index>& index);

    /**
     * @brief Duplicates the current results to create a branch.
     *
     * @return The starting index of the newly appended branch.
     */
    std::size_t create_branch();

    /**
     * @brief Clears impossible results.
     */
    void clear_impossible();

    /**
     * @brief Cleans up the results by clearing deltas that are one and removing impossible results.
     */
    void clean_up();

    /**
     * @brief Checks if the TemplateResult is valid.
     *
     * @return true if the TemplateResult is valid and false otherwise.
     */
    inline explicit operator bool() const { return !this->results.empty(); }
};

/**
 * @class WickOperatorTemplate
 * @brief A template for creating Wick operators.
 */
struct WickOperatorTemplate {
    std::vector<IndexComparison> indexComparison;  ///< The vector of index comparisons.
    Momentum momentum_difference;                  ///< The momentum difference.
    OperatorType type;                             ///< The type of the operator.

    /**
     * @brief Generates the valid Wick-operator results for a pair of normal operators.
     *
     * @param left The left operator.
     * @param right The right operator.
     * @return The generated results, or an empty result if the pair does not match this template.
     */
    TemplateResult create_from_operators(const Operator& left, const Operator& right) const;

private:
    /**
     * @brief Handles the creation of SC type operators.
     *
     * @param left The left operator.
     * @param right The right operator.
     * @return TemplateResult The result of the creation.
     */
    TemplateResult _handle_sc_type(const Operator& left, const Operator& right) const;

    /**
     * @brief Handles the creation of NUM type operators.
     *
     * @param left The left operator.
     * @param right The right operator.
     * @return TemplateResult The result of the creation.
     */
    TemplateResult _handle_num_type(const Operator& left, const Operator& right) const;
};

// Inline definitions
void TemplateResult::SingleResult::clear_delta_equals_one() {
    auto new_end = std::remove_if(this->index_deltas.begin(), this->index_deltas.end(),
                                  [](const KroneckerDelta<Index>& delta) { return delta.first == delta.second; });
    this->index_deltas.erase(new_end, this->index_deltas.end());
}
bool TemplateResult::SingleResult::contains_impossible_delta() const {
    return std::any_of(this->index_deltas.begin(), this->index_deltas.end(), [](const KroneckerDelta<Index>& delta) {
        return (!is_mutable(delta.first) && !is_mutable(delta.second) && delta.first != delta.second);
    });
}

void TemplateResult::add_index_delta_range(const KroneckerDelta<Index>& index, std::size_t begin, std::size_t n) {
    operation_on_range([&index](SingleResult& res) { res.index_deltas.push_back(index); }, begin, n);
}
void TemplateResult::add_index_delta(const KroneckerDelta<Index>& index) {
    operation_on_each([&index](SingleResult& res) { res.index_deltas.push_back(index); });
}
}  // namespace mrock::symbolic_operators
#endif  // MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_WICKOPERATORTEMPLATE_HPP
