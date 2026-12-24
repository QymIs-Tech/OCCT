// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _ChFi3d_RidgePair_HeaderFile
#define _ChFi3d_RidgePair_HeaderFile

//! Two contours, by their numbers, whose roundings meet in a ridge: their lines of contact cross
//! over the face between them or stand within the tolerance of one another (ChFi3d_LayRidges).
struct ChFi3d_RidgePair
{
  int First  = 0;
  int Second = 0;
};

#endif
