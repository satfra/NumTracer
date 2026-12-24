#pragma once

#include "numtracer/codegen/runtime.hpp"
#include "numtracer/sun/sun_data.hpp"
#include "Symfull_num_kernels.hh"

namespace numtracer_kernels
{
  class Symfull_num_kernel
  {
    public:
    template<typename T5, typename T6>
    static inline auto kernel(const double& l1, const double& cos1, const double& cos2, const double& p, const T5& ZA, const T6& ZB)
    {
      using namespace numtracer;
      using namespace numtracer::compute;
      double fenv[(numtracer_kernels::symfull_num::nenv) > 0 ? (numtracer_kernels::symfull_num::nenv) : 1];
      numtracer_kernels::symfull_num::fill(fenv, l1, cos1, cos2, p);
      const auto _interp1 = ZA(sqrt(powr<2>(l1)));
      const auto _interp2 = ZB(sqrt(powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp3 = ZB(sqrt(powr<2>(l1) - (cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p)));
      const auto _interp4 = ZB(sqrt(powr<2>(l1) + 2. * cos1 * l1 * p + powr<2>(p)));
      const auto _interp5 = ZB(sqrt(powr<2>(l1) + (cos1 - sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p)));
      const auto _interp6 = ZB(sqrt(powr<2>(l1) + (-cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p)));
      const auto _interp7 = ZB(sqrt(powr<2>(l1) + (cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p)));
      const auto _den1 = powr<-1>(powr<2>(l1) + 2. * cos1 * l1 * p + powr<2>(p));
      const auto _den2 = powr<-1>(1. + powr<2>(l1) - 2. * cos1 * l1 * p + powr<2>(p));
      const auto _den3 = powr<-1>(powr<2>(l1) + (-cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p));
      const auto _den4 = powr<-1>(1. + powr<2>(l1) + (cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p));
      const auto _den5 = powr<-1>(powr<2>(l1) - (cos1 + sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p));
      const auto _den6 = powr<-1>(1. + powr<2>(l1) + (cos1 - sqrt(3. - 3. * powr<2>(cos1)) * cos2) * l1 * p + powr<2>(p));
      const auto _cse1 = -0.5 * cos1 * l1 * p;
      const auto _cse2 = -powr<2>(cos1);
      const auto _cse3 = 1. + _cse2;
      const auto _cse4 = sqrt(_cse3);
      const auto _cse5 = -0.866025403784439 * _cse4 * cos2 * l1 * p;
      const auto _cse6 = _cse1 + _cse5;
      const auto _cse7 = 0.866025403784439 * _cse4 * cos2 * l1 * p;
      const auto _cse8 = _cse1 + _cse7;
      // clang-format off
      return fma(-1., _cse8 * _den2 * _den5 * _interp1 * _interp2 * _interp3 * numtracer_kernels::symfull_num::tr0(fenv), fma(_den3, _den4 * _interp1 * _interp6 * _interp7 * numtracer_kernels::symfull_num::tr11(fenv), fma(_den2, _den5 * _interp1 * _interp2 * _interp3 * numtracer_kernels::symfull_num::tr1(fenv), fma(-1., _cse6 * _den1 * _den6 * _interp1 * _interp4 * _interp5 * numtracer_kernels::symfull_num::tr2(fenv), fma(_den1, _den6 * _interp1 * _interp4 * _interp5 * numtracer_kernels::symfull_num::tr3(fenv), fma(_den5, _den6 * _interp1 * _interp3 * _interp5 * numtracer_kernels::symfull_num::tr5(fenv), fma(-1., _cse6 * _den2 * _den3 * _interp1 * _interp2 * _interp6 * numtracer_kernels::symfull_num::tr6(fenv), fma(_den2, _den3 * _interp1 * _interp2 * _interp6 * numtracer_kernels::symfull_num::tr7(fenv), fma(-1., _cse8 * _den1 * _den4 * _interp1 * _interp4 * _interp7 * numtracer_kernels::symfull_num::tr8(fenv), fma(_den1, _den4 * _interp1 * _interp4 * _interp7 * numtracer_kernels::symfull_num::tr9(fenv), fma(-1., _den3 * _den4 * _interp1 * _interp6 * _interp7 * numtracer_kernels::symfull_num::tr10(fenv) * cos1 * l1 * p, fma(-1., _den5 * _den6 * _interp1 * _interp3 * _interp5 * numtracer_kernels::symfull_num::tr4(fenv) * cos1 * l1 * p, 0.))))))))))));
      // clang-format on
    }

    template<typename T2, typename T3>
    static inline auto constant(const double& p, const T2& ZA, const T3& ZB)
    {
      return 0.;
    }
  };
}
using numtracer_kernels::Symfull_num_kernel;