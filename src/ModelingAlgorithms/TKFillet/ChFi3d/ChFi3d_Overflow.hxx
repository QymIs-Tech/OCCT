// Copyright (c) 2026 QymCAD
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#ifndef _ChFi3d_Overflow_HeaderFile
#define _ChFi3d_Overflow_HeaderFile

//! What a blend does where its contact runs off the face it lies on into a face beyond an edge that
//! is no tangent continuation of it:
//! -   ChFi3d_KeepEdge (default): the blend rolls along the edge, its contact held on it;
//! -   ChFi3d_KeepSurface: the blend keeps touching the surface of its face past the edge, and is cut
//!     where it meets the face beyond, which is cut by it in turn.
enum ChFi3d_Overflow
{
  ChFi3d_KeepEdge,
  ChFi3d_KeepSurface
};

#endif // _ChFi3d_Overflow_HeaderFile
