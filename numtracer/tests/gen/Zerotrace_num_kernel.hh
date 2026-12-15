#pragma once

#include "numtracer/codegen/runtime.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Zerotrace_num_kernels.hh"

namespace numtracer_kernels
{
  class Zerotrace_num_kernel
  {
    public:
    template<typename T4, typename T5>
    static inline auto kernel(const double& l1, const double& cos1, const double& p, const T4& ZA, const T5& ZB)
    {
      using namespace numtracer;
      using namespace numtracer::compute;
      double fenv[(numtracer_kernels::zerotrace_num::nenv) > 0 ? (numtracer_kernels::zerotrace_num::nenv) : 1];
      numtracer_kernels::zerotrace_num::fill(fenv, l1, cos1, p);
      const auto _interp1 = ZA(l1);
      const auto _interp2 = ZB(l1);
      return fma(_interp1, numtracer_kernels::zerotrace_num::tr0(fenv), fma(_interp2, numtracer_kernels::zerotrace_num::tr1(fenv), 0.));
    }

    template<typename T2, typename T3>
    static inline auto constant(const double& p, const T2& ZA, const T3& ZB)
    {
      return 0.;
    }
  };
}
using numtracer_kernels::Zerotrace_num_kernel;