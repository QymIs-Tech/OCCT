// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BRepFilletAPI_G2Corner_HeaderFile
#define _BRepFilletAPI_G2Corner_HeaderFile

#include <NCollection_DataMap.hxx>
#include <NCollection_List.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Shape.hxx>

//! A CORNER OF CURVATURE CONTINUOUS ROUNDINGS LAID CURVATURE CONTINUOUS: the face a blend fills a
//! corner with (a plate approximated G1, which meets the stripes beside it with a jump of curvature
//! of 0.6 R^-1 and more) laid again as N four-sided pieces, one at each vertex of its contour, each
//! a B-spline of degree 5 holding across its outer sides the position, the tangent plane and the
//! normal curvature of the neighbour's own surface, the pieces held G2 to one another across the
//! seams that run from the middles of the borders to a centre - all solved at once by weighted
//! least squares over the plate on the contour. Each border is cut at its middle, in the corner and
//! in the neighbour alike. Measured on corners of three roundings of g2 sections (leg 0.15 and 0.3,
//! R1.5, R2, R3, set back 0 and 3): across the borders |dk| R 4.1e-4 at most and 0.017 deg, across
//! the seams 3.1e-4 R, the pieces within 2.2e-4 mm of the plate.
class BRepFilletAPI_G2Corner
{
public:
  //! The images of the faces of a shape: each face replaced, to the faces it became.
  using Images = NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>;

  //! theShape with each face of theCorners laid as pieces into theResult, the faces replaced (the
  //! corners and their neighbours) bound in theImages to the faces they became; false, theResult
  //! and theImages untouched, where a corner is no face of one loop of three or more borders, the
  //! fit does not hold, or the result is not one sound solid.
  Standard_EXPORT static bool Lay(const TopoDS_Shape&                   theShape,
                                  const NCollection_List<TopoDS_Shape>& theCorners,
                                  TopoDS_Shape&                         theResult,
                                  Images&                               theImages);
};

#endif // _BRepFilletAPI_G2Corner_HeaderFile
