#pragma once

#include "numtracer/codegen/runtime.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Sqsumb_num_kernels.hh"

namespace numtracer_kernels
{
  class Sqsumb_num_kernel
  {
    public:
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p)
    {
      using namespace numtracer;
      using namespace numtracer::compute;
      double fenv[(numtracer_kernels::sqsumb_num::nenv) > 0 ? (numtracer_kernels::sqsumb_num::nenv) : 1];
      numtracer_kernels::sqsumb_num::fill(fenv, l1, cos1, cos2, p);
      return fma(numtracer_kernels::sqsumb_num::tr1(fenv), cos1 * l1 * p, fma(numtracer_kernels::sqsumb_num::tr0(fenv), powr<2>(cos1) * powr<2>(l1) * powr<2>(p), numtracer_kernels::sqsumb_num::tr2(fenv)));
    }

    static inline auto constant(const double& p)
    {
      return 0.;
    }
  };
}
using numtracer_kernels::Sqsumb_num_kernel;