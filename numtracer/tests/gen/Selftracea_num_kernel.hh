#pragma once

#include "numtracer/codegen/runtime.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Selftracea_num_kernels.hh"

namespace numtracer_kernels
{
  class Selftracea_num_kernel
  {
    public:
    template<typename T6, typename T7>
    static inline auto kernel(const double& l0, const double& l1, const double& cos1, const double& p0, const double& p, const T6& Mq, const T7& Zq)
    {
      using namespace numtracer;
      using namespace numtracer::compute;
      double fenv[(numtracer_kernels::selftracea_num::nenv) > 0 ? (numtracer_kernels::selftracea_num::nenv) : 1];
      numtracer_kernels::selftracea_num::fill(fenv, l0, l1, cos1, p0, p);
      const auto _interp1 = Mq(l1);
      return _interp1 * numtracer_kernels::selftracea_num::tr0(fenv);
    }

    template<typename T2, typename T3>
    static inline auto constant(const double& p, const T2& Mq, const T3& Zq)
    {
      return 0.;
    }
  };
}
using numtracer_kernels::Selftracea_num_kernel;