// Copyright (c) 2009  INRIA Sophia-Antipolis (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Sebastien Loriot
// This predicates was generated using the fpg tool written by Andreas Meyer.
//

#ifndef CGAL_INTERNAL_STATIC_FILTERS_POWER_TEST_3_H
#define CGAL_INTERNAL_STATIC_FILTERS_POWER_TEST_3_H

#include <CGAL/Profile_counter.h>
#include <CGAL/utils_classes.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/Static_filter_error.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/tools.h>
#include <cmath>


namespace CGAL { namespace internal { namespace Static_filters_predicates {

  template <typename K_base>
  class Power_side_of_oriented_power_sphere_3:
    public K_base::Power_side_of_oriented_power_sphere_3
  {
    typedef typename K_base::Oriented_side    Oriented_side;
    typedef typename K_base::Weighted_point_3 Weighted_point_3;
    typedef typename K_base::FT FT;
    typedef typename K_base::Power_side_of_oriented_power_sphere_3 Base;

  public:
    using Base::operator();

    Oriented_side operator() (const Weighted_point_3& p,
                              const Weighted_point_3& q,
                              const Weighted_point_3& r,
                              const Weighted_point_3& s,
                              const Weighted_point_3& t) const
    {
      CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Power_side_of_power_sphere_3 with 4+1 wpoints", tmp);

      double px, py, pz, pwt, qx, qy, qz, qwt, rx, ry, rz, rwt, sx, sy, sz, swt, tx, ty, tz, twt;
      init_double(px, py, pz, pwt, qx, qy, qz, qwt, rx, ry, rz, rwt, (FT*)(0));
      init_double(sx, sy, sz, swt, tx, ty, tz, twt, (FT*)(0));
      Get_approx<Weighted_point_3> get_approx; // Identity functor for all objects but lazy ones
      if( fit_in_double(get_approx(p).x(), px) && fit_in_double(get_approx(p).y(), py)       &&
          fit_in_double(get_approx(p).z(), pz) && fit_in_double(get_approx(p).weight(), pwt) &&
          fit_in_double(get_approx(q).x(), qx) && fit_in_double(get_approx(q).y(), qy)       &&
          fit_in_double(get_approx(q).z(), qz) && fit_in_double(get_approx(q).weight(), qwt) &&
          fit_in_double(get_approx(r).x(), rx) && fit_in_double(get_approx(r).y(), ry)       &&
          fit_in_double(get_approx(r).z(), rz) && fit_in_double(get_approx(r).weight(), rwt) &&
          fit_in_double(get_approx(s).x(), sx) && fit_in_double(get_approx(s).y(), sy)       &&
          fit_in_double(get_approx(s).z(), sz) && fit_in_double(get_approx(s).weight(), swt) &&
          fit_in_double(get_approx(t).x(), tx) && fit_in_double(get_approx(t).y(), ty)       &&
          fit_in_double(get_approx(t).z(), tz) && fit_in_double(get_approx(t).weight(), twt)
        )
      {
        CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

        double dpx = (px - tx);
        double dpy = (py - ty);
        double dpz = (pz - tz);
        double twt_pwt = (twt - pwt);
        double dpt = (((square( dpx ) + square( dpy )) + square( dpz )) + twt_pwt);
        double dqx = (qx - tx);
        double dqy = (qy - ty);
        double dqz = (qz - tz);
        double twt_qwt = (twt - qwt);
        double dqt = (((square( dqx ) + square( dqy )) + square( dqz )) + twt_qwt);
        double drx = (rx - tx);
        double dry = (ry - ty);
        double drz = (rz - tz);
        double twt_rwt = (twt - rwt);
        double drt = (((square( drx ) + square( dry )) + square( drz )) + twt_rwt);
        double dsx = (sx - tx);
        double dsy = (sy - ty);
        double dsz = (sz - tz);
        double twt_swt = (twt - swt);
        double dst = (((square( dsx ) + square( dsy )) + square( dsz )) + twt_swt);

        double RT_tmp_result = CGAL::determinant( dpx, dpy, dpz, dpt, dqx, dqy, dqz, dqt, drx, dry, drz, drt, dsx, dsy, dsz, dst );


        double max2 = max_double(CGAL::abs(dpx), CGAL::abs(dqx), CGAL::abs(drx), CGAL::abs(dsx));
        double max3 = max_double(CGAL::abs(dpy), CGAL::abs(dqy), CGAL::abs(dry), CGAL::abs(dsy));
        double max4 = max_double(CGAL::abs(dpz), CGAL::abs(dqz), CGAL::abs(drz), CGAL::abs(dsz));
        double max1 = max_double(max2, max3, max4);
        double max5 = max_double(CGAL::abs(twt_pwt), CGAL::abs(twt_qwt), CGAL::abs(twt_rwt), CGAL::abs(twt_swt));

        double lower_bound_1 = min_double(max2, max3, max4);
        double upper_bound_1 = max1;
        //handwritten workaround to handle case where all weights are equal
        //if( ((lower_bound_1 < 1.05893684636332247212e-59) || (max5 < 1.12134724458589890404e-118)) )
        if( ((lower_bound_1 < 1.05893684636332247212e-59) || (max5 < 1.12134724458589890404e-118 && max5!=0)) )
        {
          CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
          return Base::operator()(p,q,r,s,t);
        }
        else
        {
            if( ((upper_bound_1 > 3.21387608851797948065e+60) || (max5 > 1.03289995123476274781e+121)) )
            {
              CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
              return Base::operator()(p,q,r,s,t);
            }

            Oriented_side int_tmp_result;

            double eps = (1.67106803095990471147e-13 * (((max2 * max3) * max4) * max_double( max5, max1 * max1 )));


            if( (RT_tmp_result > eps) )
            {
                int_tmp_result = NEGATIVE;
            }
            else
            {
                if( (RT_tmp_result < -eps) )
                {
                    int_tmp_result = POSITIVE;
                }
                else
                {
                  CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                  return Base::operator()(p,q,r,s,t);
                }
            }
            return int_tmp_result;
        }
      }
      else
        return Base::operator()(p,q,r,s,t);
    }

    Oriented_side operator() (const Weighted_point_3& p,
                              const Weighted_point_3& q,
                              const Weighted_point_3& r,
                              const Weighted_point_3& t) const
    {

      CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Power_side_of_oriented_power_sphere_3 with 3+1 wpoints", tmp);

      double px, py, pz, pwt, qx, qy, qz, qwt, rx, ry, rz, rwt, tx, ty, tz, twt;
      init_double(px, py, pz, pwt, qx, qy, qz, qwt, (FT*)(0));
      init_double( rx, ry, rz, rwt, tx, ty, tz, twt, (FT*)(0));
      Get_approx<Weighted_point_3> get_approx; // Identity functor for all objects but lazy ones
      if( fit_in_double(get_approx(p).x(), px) && fit_in_double(get_approx(p).y(), py)       &&
          fit_in_double(get_approx(p).z(), pz) && fit_in_double(get_approx(p).weight(), pwt) &&
          fit_in_double(get_approx(q).x(), qx) && fit_in_double(get_approx(q).y(), qy)       &&
          fit_in_double(get_approx(q).z(), qz) && fit_in_double(get_approx(q).weight(), qwt) &&
          fit_in_double(get_approx(r).x(), rx) && fit_in_double(get_approx(r).y(), ry)       &&
          fit_in_double(get_approx(r).z(), rz) && fit_in_double(get_approx(r).weight(), rwt) &&
          fit_in_double(get_approx(t).x(), tx) && fit_in_double(get_approx(t).y(), ty)       &&
          fit_in_double(get_approx(t).z(), tz) && fit_in_double(get_approx(t).weight(), twt)
        )
      {
        CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

        double dpx = (px - tx);
        double dpy = (py - ty);
        double dpz = (pz - tz);
        double twt_pwt = (twt - pwt);
        double dpt = (((square( dpx ) + square( dpy )) + square( dpz )) + twt_pwt);
        double dqx = (qx - tx);
        double dqy = (qy - ty);
        double dqz = (qz - tz);
        double twt_qwt = (twt - qwt);
        double dqt = (((square( dqx ) + square( dqy )) + square( dqz )) + twt_qwt);
        double drx = (rx - tx);
        double dry = (ry - ty);
        double drz = (rz - tz);
        double twt_rwt = (twt - rwt);
        double drt = (((square( drx ) + square( dry )) + square( drz )) + twt_rwt);
        int cmp;
        int int_tmp_result;
        double RT_tmp_result = CGAL::determinant( dpx, dpy, dpt, dqx, dqy, dqt, drx, dry, drt );

        double max7 = max_double(CGAL::abs(dpz), CGAL::abs(dqz), CGAL::abs(drz));
        double max2 = max_double(CGAL::abs(dpx), CGAL::abs(dqx), CGAL::abs(drx));
        double max3 = max_double(CGAL::abs(dpy), CGAL::abs(dqy), CGAL::abs(dry));
        double max1 = max_double(max7, max2, max3);
        double max4 = max_double(CGAL::abs(twt_pwt), CGAL::abs(twt_qwt), CGAL::abs(twt_rwt));

        double lower_bound_1 = min_double(max2, max3);
        double upper_bound_1 = max1;
        //handwritten workaround to handle case where all weights are equal
        //if( ((lower_bound_1 < 2.92391967062015793913e-74) || (max4 < 8.54930624023949352313e-148)) )
        if( ((lower_bound_1 < 2.92391967062015793913e-74) || (max4 < 8.54930624023949352313e-148 && max4!=0)) )
        {
          CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
          return Base::operator()(p,q,r,t);
        }
        else
        {
            if( ((upper_bound_1 > 7.23700557733225980357e+75) || (max4 > 5.23742497263382350320e+151)) )
            {
              CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
              return Base::operator()(p,q,r,t);
            }
            double eps = (3.04426660386257731823e-14 * ((max2 * max3) * max_double( max4, max1 * max1 )));
            if( (RT_tmp_result > eps) )
            {
                int_tmp_result = 1;
            }
            else
            {
                if( (RT_tmp_result < -eps) )
                {
                    int_tmp_result = -1;
                }
                else
                {
                  CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                  return Base::operator()(p,q,r,t);
                }
            }
        }
        cmp = int_tmp_result;
        double px_rx = (px - rx);
        double qy_ry = (qy - ry);
        double qx_rx = (qx - rx);
        double py_ry = (py - ry);
        double max5 = max_double(CGAL::abs(px_rx), CGAL::abs(qx_rx));
        double max6 = max_double(CGAL::abs(qy_ry), CGAL::abs(py_ry));

        int int_tmp_result_FFWKCAA;
        double double_tmp_result;
        double_tmp_result = ((px_rx * qy_ry) - (qx_rx * py_ry));
        lower_bound_1 = min_double(max5, max6);
        upper_bound_1 = max_double(max5, max6);
        if( (lower_bound_1 < 5.00368081960964690982e-147) )
          {
            CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
            return Base::operator()(p,q,r,t);
          }
        else
          {
            if( (upper_bound_1 > 7.23700557733225980357e+75) )
              {
                CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                return Base::operator()(p,q,r,t);
              }
            double eps = (8.88720573725927976811e-16 * (max5 * max6));
            if( (double_tmp_result > eps) ) int_tmp_result_FFWKCAA = 1;
            else
              {
                if( (double_tmp_result < -eps) )
                  {
                    int_tmp_result_FFWKCAA = -1;
                  }
                else
                  {
                    CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                    return Base::operator()(p,q,r,t);
                  }
              }
          }
        return static_cast<Oriented_side>(cmp * int_tmp_result_FFWKCAA);
      }
      else
        return Base::operator()(p,q,r,t);
    }

    Oriented_side operator() (const Weighted_point_3& p,
                              const Weighted_point_3& q,
                              const Weighted_point_3& t) const
    {

      CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Power_side_of_oriented_power_sphere_3 with 2+1 wpoints", tmp);

      double px, py, pz, pwt, qx, qy, qz, qwt, tx, ty, tz, twt;
      init_double(px, py, pz, pwt, qx, qy, qz, qwt, tx, ty, tz, twt, (FT*)(0));
      Get_approx<Weighted_point_3> get_approx; // Identity functor for all objects but lazy ones
      if( fit_in_double(get_approx(p).x(), px) && fit_in_double(get_approx(p).y(), py)       &&
          fit_in_double(get_approx(p).z(), pz) && fit_in_double(get_approx(p).weight(), pwt) &&
          fit_in_double(get_approx(q).x(), qx) && fit_in_double(get_approx(q).y(), qy)       &&
          fit_in_double(get_approx(q).z(), qz) && fit_in_double(get_approx(q).weight(), qwt) &&
          fit_in_double(get_approx(t).x(), tx) && fit_in_double(get_approx(t).y(), ty)       &&
          fit_in_double(get_approx(t).z(), tz) && fit_in_double(get_approx(t).weight(), twt)
        )
      {
        CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

        double dpx = (px - tx);
        double dpy = (py - ty);
        double dpz = (pz - tz);
        double twt_pwt = (twt - pwt);
        double dpt = (((square( dpx ) + square( dpy )) + square( dpz )) + twt_pwt);
        double dqx = (qx - tx);
        double dqy = (qy - ty);
        double dqz = (qz - tz);
        double twt_qwt = (twt - qwt);
        double dqt = (((square( dqx ) + square( dqy )) + square( dqz )) + twt_qwt);
        int cmp = ((px > qx) ? 1 : ((px < qx) ? -1 : 0));
        double eps;
        double max4 = max_double(CGAL::abs(dpy), CGAL::abs(dqy));
        double max5 = max_double(CGAL::abs(dpz), CGAL::abs(dqz));
        double max2 = max_double(CGAL::abs(dpx), CGAL::abs(dqx));
        double max1 = max_double(max4, max5, max2);
        double max3 = max_double(CGAL::abs(twt_pwt), CGAL::abs(twt_qwt));
        double lower_bound_1;
        double upper_bound_1;
        if( (cmp != 0) )
        {
            int int_tmp_result;
            double double_tmp_result;
            double_tmp_result = ((dpx * dqt) - (dqx * dpt));
            lower_bound_1 = max2; // max2 <= max1
            upper_bound_1 = max1;
            //handwritten workaround to handle case where all weights are equal
            //if( ((lower_bound_1 < 4.89808663633813414271e-98) || (max3 < 2.39912526970742181620e-195)) )
            if( ((lower_bound_1 < 4.89808663633813414271e-98) || (max3 < 2.39912526970742181620e-195 && max3!=0)) )
            {
              CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
              return Base::operator()(p,q,t);
            }
            else
            {
                if( ((upper_bound_1 > 5.59936185544450928309e+101) || (max3 > 3.13528531882069776730e+203)) )
                {
                  CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                  return Base::operator()(p,q,t);
                }
                eps = (6.88858782307641768480e-15 * (max2 * max_double( max3, max1 * max1 )));
                if( (double_tmp_result > eps) )
                {
                    int_tmp_result = 1;
                }
                else
                {
                    if( (double_tmp_result < -eps) )
                    {
                        int_tmp_result = -1;
                    }
                    else
                    {
                      CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                      return Base::operator()(p,q,t);
                    }
                }
            }
            return static_cast<Oriented_side>(cmp * int_tmp_result);
        }
        cmp = ((py > qy) ? 1 : ((py < qy) ? -1 : 0));
        if( (cmp != 0) )
        {
          int int_tmp_result_FFWKCAA;
          double double_tmp_result_k60Ocge;
          double_tmp_result_k60Ocge = ((dpy * dqt) - (dqy * dpt));
          lower_bound_1 = max4; // max4 <= max1
          upper_bound_1 = max1;
          //handwritten workaround to handle case where all weights are equal
          //if( ((lower_bound_1 < 4.89808663633813414271e-98) || (max3 < 2.39912526970742181620e-195)) )
          if( ((lower_bound_1 < 4.89808663633813414271e-98) || (max3 < 2.39912526970742181620e-195 && max3!=0)) )
          {
            CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
            return Base::operator()(p,q,t);
          }
          else
          {
              if( ((upper_bound_1 > 5.59936185544450928309e+101) || (max3 > 3.13528531882069776730e+203)) )
              {
                CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                return Base::operator()(p,q,t);
              }
              eps = (6.88858782307641768480e-15 * (max4 * max_double( max3, max1 * max1 )));
              if( (double_tmp_result_k60Ocge > eps) )
              {
                  int_tmp_result_FFWKCAA = 1;
              }
              else
              {
                  if( (double_tmp_result_k60Ocge < -eps) )
                  {
                      int_tmp_result_FFWKCAA = -1;
                  }
                  else
                  {
                    CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                    return Base::operator()(p,q,t);
                  }
              }
          }
          return static_cast<Oriented_side>(cmp * int_tmp_result_FFWKCAA);
        }
        cmp = ((pz > qz) ? 1 : ((pz < qz) ? -1 : 0));
        int int_tmp_result_3SPBwDj;
        double double_tmp_result_k3Lzf6g = ((dpz * dqt) - (dqz * dpt));
        lower_bound_1 = max5; // max5 <= max1
        upper_bound_1 = max1;
        //handwritten workaround to handle case where all weights are equal
        //if( ((lower_bound_1 < 4.89808663633813414271e-98) || (max3 < 2.39912526970742181620e-195)) )
        if( ((lower_bound_1 < 4.89808663633813414271e-98) || (max3 < 2.39912526970742181620e-195 && max3!=0)) )
        {
          CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
          return Base::operator()(p,q,t);
        }
        else
        {
            if( ((upper_bound_1 > 5.59936185544450928309e+101) || (max3 > 3.13528531882069776730e+203)) )
            {
              CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
              return Base::operator()(p,q,t);
            }
            eps = (6.88858782307641768480e-15 * (max5 * max_double( max3, max1 * max1 )));
            if( (double_tmp_result_k3Lzf6g > eps) )
            {
                int_tmp_result_3SPBwDj = 1;
            }
            else
            {
                if( (double_tmp_result_k3Lzf6g < -eps) )
                {
                    int_tmp_result_3SPBwDj = -1;
                }
                else
                {
                  CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
                  return Base::operator()(p,q,t);
                }
            }
        }
        return static_cast<Oriented_side>(cmp * int_tmp_result_3SPBwDj);
      }
      else
        return Base::operator()(p,q,t);
    }

      };

} } }//namespace CGAL::internal::Static_filters_predicates

#endif //CGAL_INTERNAL_STATIC_FILTERS_POWER_TEST_3_H
