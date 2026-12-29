// Copyright (c) 2023 GeometryFactory Sarl (France)
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Laurent Rineau

#ifndef CGAL_TRIANGULATION_SIMPLEX_BASE_WITH_TIME_STAMP_H
#define CGAL_TRIANGULATION_SIMPLEX_BASE_WITH_TIME_STAMP_H

#define CGAL_DEPRECATED_HEADER "<CGAL/Triangulation_simplex_base_with_time_stamp.h>"
#define CGAL_REPLACEMENT_HEADER "<CGAL/Triangulation_simplex_base_with_timestamp.h>"
#include <CGAL/Installation/internal/deprecation_warning.h>

#ifndef CGAL_NO_DEPRECATED_CODE

#include <CGAL/Triangulation_simplex_base_with_timestamp.h>

namespace CGAL {

template <typename BaseWithTSBase>
using Triangulation_simplex_base_with_time_stamp CGAL_DEPRECATED = Triangulation_simplex_base_with_timestamp<BaseWithTSBase>;

} // namespace CGAL

#endif // CGAL_NO_DEPRECATED_CODE

#endif // CGAL_TRIANGULATION_SIMPLEX_BASE_WITH_TIME_STAMP_H
