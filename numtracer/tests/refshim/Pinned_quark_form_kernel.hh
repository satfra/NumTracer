#pragma once

#include "shim.hpp"

namespace DiFfRG {
  template<typename _Regulator>
  class Pinned_quark_form_kernel
  {
    public:
    using Regulator = _Regulator;

    // clang-format off
    static KOKKOS_INLINE_FUNCTION auto kernel(const double& l1, const double& cos1, const double& p, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G1, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G2, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G3, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M1, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M2, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M3, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& Gp, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& RdP)
    // clang-format on
    {
      using namespace DiFfRG;using namespace DiFfRG::compute;
      const auto _interp1 = Gp(l1);
      const auto _interp2 = G1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = G2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp4 = G3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = M1(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp6 = M2(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp7 = M3(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp8 = RdP(l1);
      const auto _cse1 = cos1 * l1;
      const auto _cse2 = -p;
      const auto _cse3 = _cse1 + _cse2;
      return -0.4444444444444445 * fma(powr<2>(_interp1), _interp5 * _interp8, fma(powr<2>(_interp1), _interp6 * _interp8, fma(powr<2>(_interp1), _interp7 * _interp8, fma(_cse3, powr<2>(_interp1) * _interp2 * _interp8 * p, fma(_cse3, powr<2>(_interp1) * _interp3 * _interp8 * p, fma(powr<2>(_interp1), _interp4 * _interp8 * cos1 * l1 * p, fma(-1., powr<2>(_interp1) * _interp4 * _interp8 * powr<2>(p), 0.)))))));
    }

    // clang-format off
    static KOKKOS_INLINE_FUNCTION auto constant(const double& p, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G1, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G2, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& G3, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M1, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M2, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& M3, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& Gp, const DiFfRG::kernel_handle_t<SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>, double>& RdP)
    // clang-format on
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
} using DiFfRG::Pinned_quark_form_kernel;