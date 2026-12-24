#pragma once

#include "numtracer/codegen/runtime.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Symred_num_kernels.hh"

namespace numtracer_kernels
{
  class Symred_num_kernel
  {
    public:
    template<typename T5, typename T6>
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const T5& ZA, const T6& ZB)
    {
      using namespace numtracer;
      using namespace numtracer::compute;
      double fenv[(numtracer_kernels::symred_num::nenv) > 0 ? (numtracer_kernels::symred_num::nenv) : 1];
      numtracer_kernels::symred_num::fill(fenv, l1, cos1, cos2, p);
      const auto _interp1 = ZA(sqrt(powr<2>(l1)));
      const auto _interp2 = ZB(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = ZB(sqrt(powr<2>(l1) - (cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p)));
      const auto _den1 = powr<-1>(1. + powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      const auto _den2 = powr<-1>(powr<2>(l1) - (cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p));
      return -3. * fma(-2., _den1 * _den2 * _interp1 * _interp2 * _interp3 * numtracer_kernels::symred_num::tr1(fenv), fma(-1., _den1 * _den2 * _interp1 * _interp2 * _interp3 * numtracer_kernels::symred_num::tr0(fenv) * cos1 * l1 * p, fma(1.732050807568877, _den1 * _den2 * _interp1 * _interp2 * _interp3 * numtracer_kernels::symred_num::tr0(fenv) * sqrt(1. - powr<2>(cos1)) * cos2 * l1 * p, 0.)));
    }

    template<typename T2, typename T3>
    static inline auto constant(const double& p, const T2& ZA, const T3& ZB)
    {
      return 0.;
    }
  };
}
using numtracer_kernels::Symred_num_kernel;