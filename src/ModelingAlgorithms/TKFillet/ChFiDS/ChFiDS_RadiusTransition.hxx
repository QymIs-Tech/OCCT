// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _ChFiDS_RadiusTransition_HeaderFile
#define _ChFiDS_RadiusTransition_HeaderFile

//! How the radius of a fillet runs between the radii given at points along its spine: a smooth
//! curve through them (the default), or a straight line between each two.
enum class ChFiDS_RadiusTransition
{
  Smooth,
  Straight
};

#endif // _ChFiDS_RadiusTransition_HeaderFile
