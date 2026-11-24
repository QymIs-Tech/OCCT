// Copyright (c) 2026 OPEN CASCADE SAS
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

#include <ChFi3d_Builder_0.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <Geom_BSplineSurface.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Precision.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <cmath>

#include <gtest/gtest.h>

namespace
{

//! A face on a BSpline surface of degree 1 by 1 over x from 0 to 20 and y from 0 to 10: flat (z = 0) up to its C0
//! knot at u = 0.5 (x = 10) and rising to z = 5 past it, cut at the knot to `theULast` along u.
TopoDS_Face CreasedFace(const double theULast)
{
  NCollection_Array2<gp_Pnt> aPoles(1, 3, 1, 2);
  const double               aX[3] = {0.0, 10.0, 20.0};
  const double               aZ[3] = {0.0, 0.0, 5.0};
  for (int i = 1; i <= 3; ++i)
  {
    aPoles.SetValue(i, 1, gp_Pnt(aX[i - 1], 0.0, aZ[i - 1]));
    aPoles.SetValue(i, 2, gp_Pnt(aX[i - 1], 10.0, aZ[i - 1]));
  }
  NCollection_Array1<double> aUKnots(1, 3);
  aUKnots.SetValue(1, 0.0);
  aUKnots.SetValue(2, 0.5);
  aUKnots.SetValue(3, 1.0);
  NCollection_Array1<int> aUMults(1, 3);
  aUMults.SetValue(1, 2);
  aUMults.SetValue(2, 1);
  aUMults.SetValue(3, 2);
  NCollection_Array1<double> aVKnots(1, 2);
  aVKnots.SetValue(1, 0.0);
  aVKnots.SetValue(2, 1.0);
  NCollection_Array1<int> aVMults(1, 2);
  aVMults.SetValue(1, 2);
  aVMults.SetValue(2, 2);
  occ::handle<Geom_BSplineSurface> aSurface =
    new Geom_BSplineSurface(aPoles, aUKnots, aVKnots, aUMults, aVMults, 1, 1);
  return BRepBuilderAPI_MakeFace(aSurface, 0.0, theULast, 0.0, 1.0, Precision::Confusion()).Face();
}

//! The rise along x of the surface `theSurface` reads at u = 0.5 (the knot) and v = 0.5: dz/du over dx/du.
double RiseAtTheKnot(const BRepAdaptor_Surface& theSurface)
{
  gp_Pnt aPoint;
  gp_Vec aDU;
  gp_Vec aDV;
  theSurface.D1(0.5, 0.5, aPoint, aDU, aDV);
  return aDU.Z() / aDU.X();
}

} // namespace

//! THE SIDE OF A FACE CUT AT A C0 KNOT OF ITS BSPLINE IS READ ON ITS OWN SPAN: the face holds the flat half of a
//! surface creased at u = 0.5 and ends at the crease; at its edge there the side surface reads the flat span (rise 0),
//! while the bare surface reads the span past the knot (rise 0.5, a half of 5 over 10) - the test tells the two apart.
//! The whole creased face, cut at the surface's own ends, reads at the knot what its bare surface reads: the bounds
//! change only what a face cut inside the surface reads.
TEST(ChFi3d_SideSurfaceTest, AFaceCutAtAC0KnotOfItsBSplineIsReadOnItsOwnSpan)
{
  const TopoDS_Face          aFlatHalf = CreasedFace(0.5);
  const BRepAdaptor_Surface  aSide     = ChFi3d_SideSurface(aFlatHalf);
  const BRepAdaptor_Surface  aBare(aFlatHalf, false);
  EXPECT_NEAR(RiseAtTheKnot(aSide), 0.0, 1e-9);
  EXPECT_NEAR(RiseAtTheKnot(aBare), 0.5, 1e-9);
  const TopoDS_Face         aWhole = CreasedFace(1.0);
  const BRepAdaptor_Surface aWholeSide = ChFi3d_SideSurface(aWhole);
  const BRepAdaptor_Surface aWholeBare(aWhole, false);
  EXPECT_NEAR(RiseAtTheKnot(aWholeSide), RiseAtTheKnot(aWholeBare), 1e-12);
}
