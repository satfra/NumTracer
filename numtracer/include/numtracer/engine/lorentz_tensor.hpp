/// @file lorentz_tensor.hpp
/// @brief @ref numtracer::LorentzTensor, a tensor given by its components, and the contraction of a product
///        of such tensors.
///
/// A sum of products over open indices, e.g. a vertex, becomes one tensor. A product of sums is then contracted
/// two tensors at a time, instead of being multiplied out into a Lorentz net with one term for each combination
/// of summands: for a pentagon of three-gluon vertices with a five-gluon projector these are 10^4 terms and more.
#pragma once

#include "numtracer/core/export.hpp" // NUMTRACER_DEFINE_BODIES
#include "numtracer/poly/poly.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <utility>
#include <vector>

namespace numtracer::inline engine
{

  /// @brief A tensor given by its components: one polynomial for each value of its Lorentz indices.
  ///
  /// Made by @ref Frame::tensor.
  struct LorentzTensor {
    std::vector<int> ids;      ///< the labels of the indices, all different
    std::vector<Poly> entries; ///< the components, `4^ids.size()` of them; the first index runs slowest
  };

#if NUMTRACER_DEFINE_BODIES

  namespace ndetail
  {
    /// @brief Sums of products of polynomials, with equal monomials collected while multiplying.
    ///
    /// Contracting two tensors produces many more products than different monomials, so they are looked up in a
    /// hash table instead of sorting all products as @ref poly::Poly does. For that, the lists of inverse atoms
    /// are numbered: a monomial is then two words and a number.
    class SumOfProducts
    {
    public:
      /// A polynomial with numbered atom lists.
      struct Terms {
        struct Term {
          std::uint64_t p0, p1;
          std::uint32_t atoms;
          Cx value;
        };
        std::vector<Term> terms;
        const Poly *poly = nullptr;
        bool packed = true; ///< false: some exponents are not in the packed words
      };

      Terms number(const Poly &poly)
      {
        Terms result;
        result.poly = &poly;
        result.terms.reserve(poly.terms.size());
        for (const auto &[monomial, value] : poly.terms) {
          if (monomial.e.overflow) result.packed = false;
          result.terms.push_back({monomial.e.packed[0], monomial.e.packed[1], number(monomial.atoms), value});
        }
        return result;
      }

      void add(const Terms &a, const Terms &b)
      {
        if (!a.packed || !b.packed) {
          rest_ = std::move(rest_) + *a.poly * *b.poly;
          return;
        }
        for (const Terms::Term &x : a.terms)
          for (const Terms::Term &y : b.terms) {
            const std::uint64_t p0 = x.p0 + y.p0, p1 = x.p1 + y.p1;
            if (((carry(x.p0, y.p0, p0) | carry(x.p1, y.p1, p1)) & MonoExp::kFieldTop) != 0) {
              // An exponent does not fit into its field, so this one product has to be done on its own
              rest_ = std::move(rest_) + single(*a.poly, x, a) * single(*b.poly, y, b);
              continue;
            }
            const Cx value = x.value * y.value;
            Slot &slot = find(p0, p1, product(x.atoms, y.atoms));
            slot.value = slot.value + value;
            slot.size += std::abs(value.re) + std::abs(value.im);
          }
      }

      /// The sum so far; afterwards it is 0 again. What cancels up to rounding errors is dropped.
      Poly take(int nsym)
      {
        PolyScratch scratch;
        scratch.reserve(used_.size());
        for (const std::uint32_t position : used_) {
          Slot &slot = slots_[position];
          if (std::abs(slot.value.re) + std::abs(slot.value.im) > kRounding * slot.size) {
            auto &[monomial, value] = scratch.emplace_back();
            monomial.e.packed = {slot.p0, slot.p1};
            monomial.atoms = lists_[slot.atoms];
            value = slot.value;
          }
          slot = {};
        }
        used_.clear();
        Poly sum = PolyFactory::from_scratch(nsym, std::move(scratch));
        if (!rest_.empty()) sum = std::move(sum) + std::move(rest_);
        rest_ = {};
        return sum;
      }

    private:
      static constexpr double kRounding = 1e-13;
      static constexpr std::uint32_t kNone = 0xffffffff;

      struct Slot {
        std::uint64_t p0 = 0, p1 = 0;
        std::uint32_t atoms = kNone;
        Cx value{0, 0};
        double size = 0; ///< the sum of the absolute values of what was added
      };

      std::vector<Slot> slots_ = std::vector<Slot>(1024); ///< a power of two of them
      std::vector<std::uint32_t> used_;
      std::vector<MonoAtoms> lists_;
      std::map<MonoAtoms, std::uint32_t> numbers_;
      std::vector<std::vector<std::uint32_t>> products_; ///< the number of the product of two lists
      Poly rest_;                                        ///< products with exponents that cannot be packed

      static std::uint64_t carry(std::uint64_t a, std::uint64_t b, std::uint64_t sum)
      {
        return (a & b) | ((a | b) & ~sum);
      }

      static Poly single(const Poly &poly, const Terms::Term &term, const Terms &terms)
      {
        Poly result = poly;
        const auto position = &term - terms.terms.data();
        result.terms = {poly.terms[static_cast<std::size_t>(position)]};
        return result;
      }

      std::uint32_t number(const MonoAtoms &atoms)
      {
        const auto [it, added] = numbers_.try_emplace(atoms, static_cast<std::uint32_t>(lists_.size()));
        if (added) {
          lists_.push_back(atoms);
          products_.emplace_back();
        }
        return it->second;
      }

      std::uint32_t product(std::uint32_t a, std::uint32_t b)
      {
        if (b < products_[a].size() && products_[a][b] != kNone) return products_[a][b];
        MonoAtoms merged = lists_[a];
        merged.insert(merged.end(), lists_[b].begin(), lists_[b].end());
        std::sort(merged.begin(), merged.end());
        const std::uint32_t result = number(merged);
        if (products_[a].size() <= b) products_[a].resize(lists_.size(), kNone);
        return products_[a][b] = result;
      }

      Slot &find(std::uint64_t p0, std::uint64_t p1, std::uint32_t atoms)
      {
        if (2 * used_.size() >= slots_.size()) grow();
        const std::size_t position = search(p0, p1, atoms);
        Slot &slot = slots_[position];
        if (slot.atoms == kNone) {
          slot.p0 = p0;
          slot.p1 = p1;
          slot.atoms = atoms;
          used_.push_back(static_cast<std::uint32_t>(position));
        }
        return slot;
      }

      std::size_t search(std::uint64_t p0, std::uint64_t p1, std::uint32_t atoms) const
      {
        std::uint64_t hash = (p0 ^ (p1 * 0x9e3779b97f4a7c15ULL) ^ atoms) * 0xff51afd7ed558ccdULL;
        hash ^= hash >> 32;
        const std::size_t mask = slots_.size() - 1;
        std::size_t position = hash & mask;
        while (slots_[position].atoms != kNone &&
               (slots_[position].p0 != p0 || slots_[position].p1 != p1 || slots_[position].atoms != atoms))
          position = (position + 1) & mask;
        return position;
      }

      void grow()
      {
        std::vector<Slot> old(2 * slots_.size());
        old.swap(slots_);
        for (std::uint32_t &position : used_) {
          const Slot &slot = old[position];
          position = static_cast<std::uint32_t>(search(slot.p0, slot.p1, slot.atoms));
          slots_[position] = slot;
        }
      }
    };

    /// @brief The contraction of a product of tensors, two at a time.
    class TensorContraction
    {
    public:
      TensorContraction(int nsym, const std::vector<Poly> &denominators, const std::vector<std::vector<int>> &units)
          : nsym_(nsym), denominators_(denominators), units_(units)
      {
      }

      /// The product of @p tensors, in which every index has to occur twice.
      Poly operator()(std::vector<LorentzTensor> tensors)
      {
        for (LorentzTensor &tensor : tensors)
          tensor = trace(std::move(tensor));
        while (tensors.size() > 1) {
          std::size_t first = 0, second = 1;
          double lowest = -1;
          for (std::size_t i = 0; i < tensors.size(); ++i)
            for (std::size_t j = i + 1; j < tensors.size(); ++j)
              if (const double cost = products(tensors[i], tensors[j]); lowest < 0 || cost < lowest) {
                lowest = cost;
                first = i;
                second = j;
              }
          tensors[first] = contract(tensors[first], tensors[second]);
          tensors.erase(tensors.begin() + static_cast<std::ptrdiff_t>(second));
        }
        return tensors.empty() ? PolyFactory::constant(nsym_, Cx{1, 0}) : std::move(tensors.front().entries.front());
      }

    private:
      int nsym_;
      const std::vector<Poly> &denominators_;
      const std::vector<std::vector<int>> &units_;
      SumOfProducts sum_;

      Poly reduced(Poly poly) const
      {
        return divThroughMonomialAtoms(reduce_units(std::move(poly), units_), denominators_);
      }

      static bool contains(const std::vector<int> &ids, int id)
      {
        return std::find(ids.begin(), ids.end(), id) != ids.end();
      }

      /// For each component of a tensor, its position if only the indices in @p kept count.
      static std::vector<std::uint32_t> positions(const std::vector<int> &ids, const std::vector<int> &kept)
      {
        std::vector<std::uint32_t> result{0};
        for (const int id : ids) {
          const auto place = std::find(kept.begin(), kept.end(), id);
          const std::uint32_t step = place == kept.end() ? 0 : 1u << (2 * (kept.end() - place - 1));
          std::vector<std::uint32_t> next;
          for (const std::uint32_t position : result)
            for (std::uint32_t value = 0; value < 4; ++value)
              next.push_back(position + value * step);
          result = std::move(next);
        }
        return result;
      }

      static std::vector<int> common(const LorentzTensor &a, const LorentzTensor &b)
      {
        std::vector<int> ids;
        std::copy_if(a.ids.begin(), a.ids.end(), std::back_inserter(ids), [&](int id) { return contains(b.ids, id); });
        return ids;
      }

      /// The products of monomials that the contraction of two tensors takes.
      static double products(const LorentzTensor &a, const LorentzTensor &b)
      {
        const std::vector<int> summed = common(a, b);
        const auto monomials = [&](const LorentzTensor &tensor) {
          std::vector<double> number(std::size_t(1) << (2 * summed.size()), 0.);
          const std::vector<std::uint32_t> position = positions(tensor.ids, summed);
          for (std::size_t i = 0; i < position.size(); ++i)
            number[position[i]] += static_cast<double>(tensor.entries[i].terms.size());
          return number;
        };
        const std::vector<double> of_a = monomials(a), of_b = monomials(b);
        double sum = 0;
        for (std::size_t i = 0; i < of_a.size(); ++i)
          sum += of_a[i] * of_b[i];
        return sum;
      }

      /// Sums over the indices that occur twice in the tensor.
      LorentzTensor trace(LorentzTensor tensor) const
      {
        LorentzTensor result;
        for (const int id : tensor.ids)
          if (std::count(tensor.ids.begin(), tensor.ids.end(), id) == 1) result.ids.push_back(id);
        if (result.ids.size() == tensor.ids.size()) return tensor;
        result.entries.assign(std::size_t(1) << (2 * result.ids.size()), PolyFactory::zero(nsym_));
        const std::vector<std::uint32_t> position = positions(tensor.ids, result.ids);
        for (std::size_t i = 0; i < tensor.entries.size(); ++i) {
          const auto value = [&](std::size_t place) { return (i >> (2 * (tensor.ids.size() - 1 - place))) & 3; };
          bool diagonal = true;
          for (std::size_t x = 0; x < tensor.ids.size(); ++x)
            for (std::size_t y = x + 1; y < tensor.ids.size(); ++y)
              diagonal = diagonal && (tensor.ids[x] != tensor.ids[y] || value(x) == value(y));
          if (diagonal)
            result.entries[position[i]] = std::move(result.entries[position[i]]) + std::move(tensor.entries[i]);
        }
        return result;
      }

      LorentzTensor contract(const LorentzTensor &a, const LorentzTensor &b)
      {
        const std::vector<int> summed = common(a, b);
        LorentzTensor result;
        for (const LorentzTensor *tensor : {&a, &b})
          std::copy_if(tensor->ids.begin(), tensor->ids.end(), std::back_inserter(result.ids),
                       [&](int id) { return !contains(summed, id); });

        // The components that are not 0, by the values of the summed indices and by their place in the result
        struct Component {
          std::uint32_t summed, position;
          SumOfProducts::Terms terms;
        };
        const auto components = [&](const LorentzTensor &tensor) {
          const std::vector<std::uint32_t> inner = positions(tensor.ids, summed);
          const std::vector<std::uint32_t> outer = positions(tensor.ids, result.ids);
          std::map<std::uint32_t, std::vector<Component>> sorted;
          for (std::size_t i = 0; i < tensor.entries.size(); ++i)
            if (!tensor.entries[i].empty())
              sorted[outer[i]].push_back({inner[i], outer[i], sum_.number(tensor.entries[i])});
          return sorted;
        };
        const auto of_a = components(a), of_b = components(b);

        result.entries.assign(std::size_t(1) << (2 * result.ids.size()), PolyFactory::zero(nsym_));
        for (const auto &[row, left] : of_a)
          for (const auto &[column, right] : of_b) {
            // Both are ordered by the summed indices, if these are in the same order in the two tensors
            for (const Component &x : left)
              for (const Component &y : right)
                if (x.summed == y.summed) sum_.add(x.terms, y.terms);
            result.entries[row + column] = reduced(sum_.take(nsym_));
          }
        return result;
      }
    };
  } // namespace ndetail

#endif // NUMTRACER_DEFINE_BODIES

} // namespace numtracer::inline engine
