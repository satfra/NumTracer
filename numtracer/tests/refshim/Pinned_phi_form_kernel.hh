#pragma once

#include "shim.hpp"

namespace DiFfRG {
  template<typename _Regulator>
  class Pinned_phi_form_kernel
  {
    public:
    using Regulator = _Regulator;

    static KOKKOS_INLINE_FUNCTION auto kernel(const double& l1, const double& cos1, const double& p, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G1, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G2, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G3, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& RdQ)
    {
      using namespace DiFfRG;using namespace DiFfRG::compute;
      const auto _interp1 = G3(l1);
      const auto _interp2 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp4 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = G2(l1);
      const auto _interp6 = G1(l1);
      const auto _interp7 = M(l1);
      const auto _interp8 = M(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp9 = RdQ(l1);
      const auto _cse1 = -cos1 * p;
      const auto _cse2 = _cse1 + l1;
      const auto _cse3 = 3. * _interp2;
      // clang-format off
      return 0.1666666666666667 * fma(8., _cse2 * _interp2 * powr<2>(_interp7) * _interp9 * l1, fma(8., _cse2 * _interp3 * powr<2>(_interp7) * _interp9 * l1, fma(8., _cse2 * _interp4 * powr<2>(_interp7) * _interp9 * l1, fma(16., _interp1 * _interp7 * _interp8 * _interp9 * powr<2>(l1), fma(16., _interp5 * _interp7 * _interp8 * _interp9 * powr<2>(l1), fma(16., _interp6 * _interp7 * _interp8 * _interp9 * powr<2>(l1), fma(-1., _cse2 * _cse3 * powr<2>(_interp1) * _interp9 * powr<3>(l1), fma(-3., _cse2 * powr<2>(_interp1) * _interp3 * _interp9 * powr<3>(l1), fma(-2., _cse2 * powr<2>(_interp1) * _interp4 * _interp9 * powr<3>(l1), fma(-1., _cse2 * _cse3 * powr<2>(_interp5) * _interp9 * powr<3>(l1), fma(-2., _cse2 * _interp3 * powr<2>(_interp5) * _interp9 * powr<3>(l1), fma(-3., _cse2 * _interp4 * powr<2>(_interp5) * _interp9 * powr<3>(l1), fma(-2., _cse2 * _interp2 * powr<2>(_interp6) * _interp9 * powr<3>(l1), fma(-3., _cse2 * _interp3 * powr<2>(_interp6) * _interp9 * powr<3>(l1), fma(-3., _cse2 * _interp4 * powr<2>(_interp6) * _interp9 * powr<3>(l1), 0.)))))))))))))));
      // clang-format on
    }

    static KOKKOS_INLINE_FUNCTION auto constant(const double& p, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G1, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G2, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G3, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& RdQ)
    {
      using namespace DiFfRG;using namespace DiFfRG::compute;
      return 0.;
    }
    private:
    static KOKKOS_INLINE_FUNCTION auto RB(const auto& k2, const auto& p2)
    {
      return Regulator::RB(k2, p2);
    }

    static KOKKOS_INLINE_FUNCTION auto RF(const auto& k2, const auto& p2)
    {
      return Regulator::RF(k2, p2);
    }

    static KOKKOS_INLINE_FUNCTION auto RBdot(const auto& k2, const auto& p2)
    {
      return Regulator::RBdot(k2, p2);
    }

    static KOKKOS_INLINE_FUNCTION auto RFdot(const auto& k2, const auto& p2)
    {
      return Regulator::RFdot(k2, p2);
    }

    static KOKKOS_INLINE_FUNCTION auto dq2RB(const auto& k2, const auto& p2)
    {
      return Regulator::dq2RB(k2, p2);
    }

    static KOKKOS_INLINE_FUNCTION auto dq2RF(const auto& k2, const auto& p2)
    {
      return Regulator::dq2RF(k2, p2);
    }
  };
} using DiFfRG::Pinned_phi_form_kernel;