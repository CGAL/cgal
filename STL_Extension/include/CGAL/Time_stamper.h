// Copyright (c) 2014 GeometryFactory Sarl (France)
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Jane Tournois

#ifndef CGAL_TIME_STAMPER_H
#define CGAL_TIME_STAMPER_H

#define CGAL_DEPRECATED_HEADER "<CGAL/Time_stamper.h>"
#define CGAL_REPLACEMENT_HEADER "<CGAL/Timestamper.h>"
#include <CGAL/Installation/internal/deprecation_warning.h>

#ifndef CGAL_NO_DEPRECATED_CODE

#include <CGAL/Timestamper.h>

namespace CGAL {

template <typename T>
using Time_stamper CGAL_DEPRECATED = Timestamper<T>;

template <typename T>
using No_time_stamp CGAL_DEPRECATED = No_timestamp<T>;

template <typename T>
using Time_stamper_impl CGAL_DEPRECATED = Timestamper_impl<T>;

} // namespace CGAL

#endif // CGAL_NO_DEPRECATED_CODE

#endif // CGAL_TIME_STAMPER_H
