#pragma once

#include "numtracer/codegen/runtime.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Diagfusepinref_num_kernels.hh"

namespace numtracer_kernels
{
  class Diagfusepinref_num_kernel
  {
    public:
    template<typename T6>
    static inline auto kernel(const double& l0, const double& l1, const double& cos1, const double& p0, const double& p, const T6& Z)
    {
      using namespace numtracer;
      using namespace numtracer::compute;
      double fenv[(numtracer_kernels::diagfusepinref_num::nenv) > 0 ? (numtracer_kernels::diagfusepinref_num::nenv) : 1];
      numtracer_kernels::diagfusepinref_num::fill(fenv, l0, l1, cos1, p0, p);
      const auto _interp1 = Z(l1);
      return 0.5 * _interp1 * numtracer_kernels::diagfusepinref_num::tr0(fenv);
    }

    template<typename T2>
    static inline auto constant(const double& p, const T2& Z)
    {
      return 0.;
    }
  };
}
using numtracer_kernels::Diagfusepinref_num_kernel;