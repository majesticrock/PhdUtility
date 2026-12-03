#ifndef MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_INDEXWRAPPER_HPP
#define MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_INDEXWRAPPER_HPP
/**
 * @file IndexWrapper.hpp
 * @brief Defines the Index enum and the IndexWrapper class for handling indices.
 */

#include "detail/vector_macro.hpp"

#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace mrock::symbolic_operators {

/**
 * @typedef index_base
 * @brief Defines the base type for the Index enum as unsigned char.
 */
typedef unsigned char index_base;

/**
 * @enum Index
 * @brief Enumeration of symbolic index values used throughout the symbolic operators library.
 *
 * The enum covers a set of named indices, reserved ranges for additional categories,
 * and a direct ASCII-backed range for lower-case character indices.
 *
 * The explicitly named values are:
 * - SpinUp: spin up index (0)
 * - SpinDown: spin down index (1)
 * - Sigma: sigma index (16)
 * - SigmaPrime: sigma prime index (17)
 * - GeneralSpin_S: general spin S index (18)
 * - GeneralSpin_SPrime: general spin S prime index (19)
 * - TypeA: type A index (65)
 * - TypeB: type B index (66)
 * - TypeC: type C index (67)
 * - char_a: lowercase ASCII character 'a' (97)
 * - UndefinedIndex: undefined index marker (254)
 * - NoIndex: no index marker (255)
 *
 * Lower-case ASCII characters beyond 'a' are represented implicitly by their character
 * code and can be obtained by static_cast<Index>(c) or via char_to_index(c).
 */
enum class Index : index_base {
    SpinUp = 0,
    SpinDown = 1,
    /* The gap is put here as a placeholder, if e.g., spin=1 has to be handled */
    Sigma = 16,
    SigmaPrime = 17,
    GeneralSpin_S = 18,
    GeneralSpin_SPrime = 19,
    /* The gap is put here as a placeholder, for e.g., additional spin summations */
    TypeA = 65,
    TypeB = 66,
    TypeC = 67,
    /* The ascii symbols continue here, but have no special name */
    TypeZ = 90,
    char_a = 97,
    /* The ascii symbols continue here, but have no special name */
    char_z = 122,
    Parallel = 150,
    AntiParallel = 151,
    /* The Anti-Indizes are meant for spin-1/2 systems; AntiSigma shall then mean the anti-parallel spin state to Sigma
     */
    AntiSigma = 200,
    AntiSigmaPrime = 201,
    /* Used as temporaries when evaluating products of normal-ordered operators */
    WickA = 251,
    WickB = 252,
    /* Designed as an internal placeholder. Should not be directly used */
    PlaceHolderIndex = 253,
    UndefinedIndex = 254,
    NoIndex = 255
};

/**
 * @brief Pre-increment operator for Index.
 *
 * Advances the given Index value to the next valid index and returns
 * a reference to the incremented value.
 *
 * @param index The Index value to increment.
 * @return A reference to the incremented Index.
 */
Index& operator++(Index& index);

/**
 * @brief Post-increment operator for Index.
 *
 * Advances the given Index value to the next valid index and returns
 * the original value prior to incrementing.
 *
 * @param index The Index value to increment.
 * The dummy \c int parameter distinguishes post-increment from pre-increment.
 * @return The original Index value before incrementing.
 */
Index operator++(Index& index, int);

/**
 * @brief Pre-decrement operator for Index.
 *
 * Moves the given Index value to the previous valid index and returns
 * a reference to the decremented value.
 *
 * @param index The Index value to decrement.
 * @return A reference to the decremented Index.
 */
Index& operator--(Index& index);

/**
 * @brief Post-decrement operator for Index.
 *
 * Moves the given Index value to the previous valid index and returns
 * the original value prior to decrementing.
 *
 * @param index The Index value to decrement.
 * The dummy \c int parameter distinguishes post-decrement from pre-decrement.
 * @return The original Index value before decrementing.
 */
Index operator--(Index& index, int);

/**
 * @brief Converts a character to an Index.
 *
 * This function is designed for lower-case letters but works for any ASCII representable character.
 *
 * @param c The character to convert.
 * @return The corresponding Index value.
 */
constexpr Index char_to_index(index_base c) {
    return static_cast<Index>(c);
}

/**
 * @var string_to_index
 * @brief A map that associates string representations with their corresponding Index values.
 */
inline const std::map<std::string, Index> string_to_index = {
    {"up", Index::SpinUp},         {"down", Index::SpinDown},   {"sigma", Index::Sigma},
    {"sigma'", Index::SigmaPrime}, {"S", Index::GeneralSpin_S}, {"S'", Index::GeneralSpin_SPrime},
    {"A", Index::TypeA},           {"B", Index::TypeB},         {"C", Index::TypeC},
    {"a", Index::char_a},          {"b", char_to_index('b')},   {"c", char_to_index('c')},
    {"d", char_to_index('d')},     {"e", char_to_index('e')},   {"f", char_to_index('f')},
    {"g", char_to_index('g')},     {"h", char_to_index('h')},   {"i", char_to_index('i')},
    {"j", char_to_index('j')},     {"k", char_to_index('k')},   {"l", char_to_index('l')},
    {"m", char_to_index('m')},     {"n", char_to_index('n')},   {"o", char_to_index('o')},
    {"p", char_to_index('p')},     {"q", char_to_index('q')},   {"r", char_to_index('r')},
    {"s", char_to_index('s')},     {"t", char_to_index('t')},   {"u", char_to_index('u')},
    {"v", char_to_index('v')},     {"w", char_to_index('w')},   {"x", char_to_index('x')},
    {"y", char_to_index('y')},     {"z", char_to_index('z')}};

/**
 * @brief Checks if the given index represents a variable (mutable).
 * 'Mutable' means that it is associated with a sum or similar.
 * An example is sigma; it is commonly summed over as a representation of spins.
 * Then expressions like delta_{sigma,up} can be evaluated to be one if sigma=up.
 * An Index like SpinUp is set to be non-mutable. This allows us to evaluate delta_{up,down}=0.
 *
 * An index is considered mutable if it is between 2 and 5 (inclusive).
 *
 * @param idx The index to check.
 * @return True if the index is mutable, false otherwise.
 */
constexpr bool is_mutable(const Index idx) {
    return (static_cast<index_base>(idx) >= static_cast<index_base>(Index::Sigma) &&
            static_cast<index_base>(idx) < static_cast<index_base>(Index::TypeA));
}

/**
 * @brief Overloads the stream insertion operator for the Index enum.
 *
 * @param os The output stream.
 * @param index The Index value to insert into the stream.
 * @return The output stream.
 */
std::ostream& operator<<(std::ostream& os, const Index index);

/**
 * @struct IndexWrapper
 * @brief A wrapper for a vector of Index values.
 *
 * This struct provides serialization support and comparison operators.
 */
struct IndexWrapper {
    std::vector<Index> indices;  ///< The vector of Index values.

    /**
     * @brief Serializes the IndexWrapper, required for boost support.
     * @tparam Archive The type of the archive.
     * @param ar The archive to serialize to.
     * @param version The version of the serialization.
     */
    template <class Archive>
    void serialize(Archive& ar, [[maybe_unused]] const unsigned int version) {
        ar& this->indices;
    }

    MROCK_VECTOR_WRAPPER_FILL_MEMBERS(Index, indices);

    /**
     * @brief Default constructor.
     */
    IndexWrapper() = default;

    /**
     * @brief Constructs an IndexWrapper with a single Index value.
     *
     * @param _spin The Index value to initialize with.
     */
    IndexWrapper(Index _spin) : indices(1U, _spin){};

    /**
     * @brief Constructs an IndexWrapper with a vector of Index values.
     *
     * @param _indices The vector of Index values to initialize with.
     */
    IndexWrapper(const std::vector<Index>& _indices) : indices(_indices){};

    /**
     * @brief Constructs an IndexWrapper with a vector of Index values (move semantics).
     *
     * @param _indices The vector of Index values to initialize with.
     */
    IndexWrapper(std::vector<Index>&& _indices) : indices(std::move(_indices)){};

    /**
     * @brief Constructs an IndexWrapper with an initializer list
     *
     * @param ilist the initializer list
     */
    IndexWrapper(std::initializer_list<Index> ilist) : indices(ilist){};

    /**
     * @brief Compares two IndexWrapper objects.
     *
     * @param rhs The other IndexWrapper to compare with.
     * @return The result of the comparison.
     */
    inline std::strong_ordering operator<=>(const IndexWrapper& rhs) const = default;

    /**
     * @brief Replaces every occurrence of \c target with \c replace_with.
     *
     * @param target The index to replace.
     * @param replace_with The index to insert in its place.
     */
    void replace_index(Index target, Index replace_with);

    /**
     * @brief Checks whether \c *this contains \c search
     *
     * @param search The Index to look for
     * @return Returns true if \c search was found and false otherwise
     */
    bool contains(Index search) const noexcept;
};

/**
 * @brief Overloads the stream insertion operator for the IndexWrapper struct.
 *
 * @param os The output stream.
 * @param indices The IndexWrapper to insert into the stream.
 * @return The output stream.
 */
std::ostream& operator<<(std::ostream& os, const IndexWrapper& indices);
}  // namespace mrock::symbolic_operators
#endif  // MROCK_SYMBOLIC_OPERATORS_INCLUDE_MROCK_SYMBOLIC_OPERATORS_INDEXWRAPPER_HPP
