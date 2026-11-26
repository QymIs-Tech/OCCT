// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BRepFilletAPI_RoundedBox_HeaderFile
#define _BRepFilletAPI_RoundedBox_HeaderFile

#include <BRepFilletAPI_LaidShape.hxx>

//! EVERY EDGE OF A BOX ROUNDED AT ONE RADIUS UP TO HALF ITS LEAST SIDE, laid directly: the inner
//! box (each side less twice the radius) swept by a ball - a plane per face of the box, a quarter
//! cylinder per edge, a sphere octant per vertex, the pieces of no size left out, the coinciding
//! pieces laid on one surface and merged. What the walk of the blends cannot build where a face is
//! eaten to a point: a cube of 10 rounded R5 is a ball of 523.598775598, refused by the walk
//! (ChFiDS_FaceEaten) and built a radius short (R x (1 - 1e-5)) as 26 faces with flats 1e-4 wide.
//! The box is recognised in any placement: one solid of 6 planes, 12 lines and 8 vertices standing
//! at the corners of the square frame of one vertex. The history maps each face, edge and vertex
//! of the box to the faces of the result laid for it.
class BRepFilletAPI_RoundedBox
{
public:
  //! theBody laid into theLaid with every edge rounded theRadius; false, theLaid emptied, where
  //! theBody is no box, the radius is past half its least side by more than theTol, or the pieces
  //! do not close into one solid.
  Standard_EXPORT static bool Lay(const TopoDS_Shape&      theBody,
                                  const double             theRadius,
                                  const double             theTol,
                                  BRepFilletAPI_LaidShape& theLaid);
};

#endif
