#pragma once

#include "numtracer/codegen/runtime.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Diagfusertref_num_kernels.hh"

namespace numtracer_kernels
{
  class Diagfusertref_num_kernel
  {
    public:
    template<typename T6, typename T7, typename T8>
    static inline auto kernel(const double& l0, const double& l1, const double& cos1, const double& p0, const double& p, const T6& Z, const T7& Gu, const T8& Gd)
    {
      using namespace numtracer;
      using namespace numtracer::compute;
      double fenv[(numtracer_kernels::diagfusertref_num::nenv) > 0 ? (numtracer_kernels::diagfusertref_num::nenv) : 1];
      numtracer_kernels::diagfusertref_num::fill(fenv, l0, l1, cos1, p0, p);
      const auto _interp1 = Gd(l1);
      const auto _interp2 = Gu(l1);
      const auto _interp3 = Z(l1);
      return fma(powr<2>(_interp1), _interp3 * numtracer_kernels::diagfusertref_num::tr0(fenv), fma(powr<2>(_interp2), _interp3 * numtracer_kernels::diagfusertref_num::tr0(fenv), 0.));
    }

    template<typename T2, typename T3, typename T4>
    static inline auto constant(const double& p, const T2& Z, const T3& Gu, const T4& Gd)
    {
      return 0.;
    }
  };
}
using numtracer_kernels::Diagfusertref_num_kernel;