// Copyright (c) 2025 OPEN CASCADE SAS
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

#include <gtest/gtest.h>
#include <BRep_Tool.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopExp.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepAlgoAPI_Defeaturing.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <GeomConvert.hxx>
#include <ChFi3d.hxx>
#include <BRepOffset_Status.hxx>
#include <BRepOffset.hxx>
#include <cmath>
#include <vector>
#include <gp_Pnt2d.hxx>
#include <ShapeUpgrade_ShapeDivideClosed.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <GProp_GProps.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <BRepGProp.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>

#include <BRepOffsetAPI_MakeOffsetShape.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <gp_Ax3.hxx>
#include <Geom_Plane.hxx>
#include <BRepOffset_Tool.hxx>
#include <BRepOffset_Error.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Pnt.hxx>
#include <NCollection_Array1.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <TopExp_Explorer.hxx>
#include <NCollection_List.hxx>

//=================================================================================================
// Helper function to create a circular wire
//=================================================================================================

static TopoDS_Wire MakeCircularWire(const gp_Pnt& theCenter,
                                    const gp_Dir& theNormal,
                                    double        theRadius)
{
  gp_Ax2  anAxis(theCenter, theNormal);
  gp_Circ aCirc(anAxis, theRadius);

  BRepBuilderAPI_MakeEdge anEdgeMaker(aCirc);
  if (!anEdgeMaker.IsDone())
  {
    return TopoDS_Wire();
  }

  BRepBuilderAPI_MakeWire aWireMaker(anEdgeMaker.Edge());
  if (!aWireMaker.IsDone())
  {
    return TopoDS_Wire();
  }

  return aWireMaker.Wire();
}

//=================================================================================================
// Helper function to create a rectangular wire
//=================================================================================================

static TopoDS_Wire MakeRectangularWire(const gp_Pnt& theCenter,
                                       const gp_Dir& theNormal,
                                       double        theWidth,
                                       double        theHeight)
{
  // Create rectangle centered at theCenter in a plane with theNormal
  gp_Ax2 anAxis(theCenter, theNormal);
  gp_Dir aXDir = anAxis.XDirection();
  gp_Dir aYDir = anAxis.YDirection();

  double aHalfW = theWidth / 2.0;
  double aHalfH = theHeight / 2.0;

  gp_Pnt aP1 = theCenter.Translated(gp_Vec(aXDir) * (-aHalfW) + gp_Vec(aYDir) * (-aHalfH));
  gp_Pnt aP2 = theCenter.Translated(gp_Vec(aXDir) * (aHalfW) + gp_Vec(aYDir) * (-aHalfH));
  gp_Pnt aP3 = theCenter.Translated(gp_Vec(aXDir) * (aHalfW) + gp_Vec(aYDir) * (aHalfH));
  gp_Pnt aP4 = theCenter.Translated(gp_Vec(aXDir) * (-aHalfW) + gp_Vec(aYDir) * (aHalfH));

  BRepBuilderAPI_MakeWire aWireMaker;
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aP1, aP2).Edge());
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aP2, aP3).Edge());
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aP3, aP4).Edge());
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aP4, aP1).Edge());

  if (!aWireMaker.IsDone())
  {
    return TopoDS_Wire();
  }

  return aWireMaker.Wire();
}

//=================================================================================================
// Test: Loft from circle to rectangle - thickness operation
// This test reproduces a regression introduced by commit 44be1230391
// where a "mixed connectivity" error is incorrectly reported for valid loft geometry.
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangleLoft)
{
  // Create a circular wire at Z=0
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);
  double aRadius = 50.0;

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, aRadius);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  // Create a rectangular wire at Z=100
  gp_Pnt aRectCenter(0, 0, 100);
  double aWidth  = 80.0;
  double aHeight = 60.0;

  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, aWidth, aHeight);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  // Create loft (thru sections) from circle to rectangle
  BRepOffsetAPI_ThruSections aLoftMaker(true,   // isSolid
                                        false); // isRuled
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  // Verify loft shape is valid
  BRepCheck_Analyzer aChecker(aLoftShape);
  EXPECT_TRUE(aChecker.IsValid()) << "Loft shape is not valid";

  // Attempt thickness operation (this is where the regression occurs)
  double                         anOffset = 2.0;
  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   anOffset,
                                   1.0e-3, // tolerance
                                   BRepOffset_Skin,
                                   false, // intersection
                                   false, // selfInter
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // The operation should succeed - this is valid geometry
  // Regression: commit 44be1230391 causes this to fail with BRepOffset_MixedConnectivity
  EXPECT_TRUE(aThickMaker.IsDone())
    << "ThickSolid operation failed. This may be a regression from commit 44be1230391 "
    << "where CheckMixedContinuity incorrectly flags valid loft geometry as having "
    << "mixed connectivity.";

  if (aThickMaker.IsDone())
  {
    TopoDS_Shape aThickShape = aThickMaker.Shape();
    // Note: Shape may be null even if IsDone() is true in some edge cases
    if (!aThickShape.IsNull())
    {
      BRepCheck_Analyzer aThickChecker(aThickShape);
      EXPECT_TRUE(aThickChecker.IsValid()) << "Thick solid shape is not valid";
    }
  }
}

//=================================================================================================
// Test: Loft from circle to rectangle - thickness with intersection mode
// Intersection mode was specifically mentioned in the original bug report (0030055)
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangleLoft_IntersectionMode)
{
  // Create a circular wire at Z=0
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);
  double aRadius = 50.0;

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, aRadius);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  // Create a rectangular wire at Z=100
  gp_Pnt aRectCenter(0, 0, 100);
  double aWidth  = 80.0;
  double aHeight = 60.0;

  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, aWidth, aHeight);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  // Create loft (thru sections) from circle to rectangle
  BRepOffsetAPI_ThruSections aLoftMaker(true,   // isSolid
                                        false); // isRuled
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  // Attempt thickness operation with intersection mode
  double                         anOffset = 2.0;
  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   anOffset,
                                   1.0e-3, // tolerance
                                   BRepOffset_Skin,
                                   true,  // intersection mode
                                   false, // selfInter
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // The operation should succeed - this is valid geometry
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid operation with intersection mode failed. "
                                    << "This may be a regression from commit 44be1230391.";

  if (aThickMaker.IsDone())
  {
    TopoDS_Shape aThickShape = aThickMaker.Shape();
    // Note: Shape may be null even if IsDone() is true in some edge cases
    if (!aThickShape.IsNull())
    {
      BRepCheck_Analyzer aThickChecker(aThickShape);
      EXPECT_TRUE(aThickChecker.IsValid()) << "Thick solid shape is not valid";
    }
  }
}

//=================================================================================================
// Test: Simple box thickness - should always work (baseline test)
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_SimpleBox_Baseline)
{
  // Create a simple rectangular wire
  gp_Pnt aCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aWire = MakeRectangularWire(aCenter, aNormal, 100.0, 100.0);
  ASSERT_FALSE(aWire.IsNull()) << "Failed to create rectangular wire";

  // Extrude to make a box-like solid
  BRepOffsetAPI_ThruSections aLoftMaker(true, true);

  gp_Pnt      aTopCenter(0, 0, 50);
  TopoDS_Wire aTopWire = MakeRectangularWire(aTopCenter, aNormal, 100.0, 100.0);
  ASSERT_FALSE(aTopWire.IsNull()) << "Failed to create top wire";

  aLoftMaker.AddWire(aWire);
  aLoftMaker.AddWire(aTopWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create ruled solid";

  TopoDS_Shape aShape = aLoftMaker.Shape();

  // Thickness operation on ruled surface between two rectangles
  double                         anOffset = 2.0;
  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aShape,
                                   aFacesToRemove,
                                   anOffset,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on simple ruled solid failed";

  if (aThickMaker.IsDone())
  {
    TopoDS_Shape aThickShape = aThickMaker.Shape();
    EXPECT_FALSE(aThickShape.IsNull()) << "Thick solid shape is null";
  }
}

//=================================================================================================
// Helper function to create an elliptical wire
//=================================================================================================

static TopoDS_Wire MakeEllipticalWire(const gp_Pnt& theCenter,
                                      const gp_Dir& theNormal,
                                      double        theMajorRadius,
                                      double        theMinorRadius)
{
  gp_Ax2   anAxis(theCenter, theNormal);
  gp_Elips anEllipse(anAxis, theMajorRadius, theMinorRadius);

  BRepBuilderAPI_MakeEdge anEdgeMaker(anEllipse);
  if (!anEdgeMaker.IsDone())
  {
    return TopoDS_Wire();
  }

  BRepBuilderAPI_MakeWire aWireMaker(anEdgeMaker.Edge());
  if (!aWireMaker.IsDone())
  {
    return TopoDS_Wire();
  }

  return aWireMaker.Wire();
}

//=================================================================================================
// Helper function to create a polygonal wire (regular polygon)
//=================================================================================================

static TopoDS_Wire MakePolygonalWire(const gp_Pnt& theCenter,
                                     const gp_Dir& theNormal,
                                     double        theRadius,
                                     int           theNbSides)
{
  gp_Ax2 anAxis(theCenter, theNormal);
  gp_Dir aXDir = anAxis.XDirection();
  gp_Dir aYDir = anAxis.YDirection();

  BRepBuilderAPI_MakePolygon aPolygon;

  for (int i = 0; i <= theNbSides; ++i)
  {
    double anAngle = 2.0 * M_PI * i / theNbSides;
    gp_Pnt aPnt    = theCenter.Translated(gp_Vec(aXDir) * theRadius * cos(anAngle)
                                       + gp_Vec(aYDir) * theRadius * sin(anAngle));
    aPolygon.Add(aPnt);
  }

  aPolygon.Close();

  if (!aPolygon.IsDone())
  {
    return TopoDS_Wire();
  }

  return aPolygon.Wire();
}

//=================================================================================================
// Test: Loft from circle to ellipse - smooth transition, should work
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToEllipseLoft)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      anEllipseCenter(0, 0, 100);
  TopoDS_Wire anEllipseWire = MakeEllipticalWire(anEllipseCenter, aNormal, 60.0, 40.0);
  ASSERT_FALSE(anEllipseWire.IsNull()) << "Failed to create elliptical wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(anEllipseWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Circle to ellipse is a smooth transition - should work
  EXPECT_TRUE(aThickMaker.IsDone())
    << "ThickSolid on circle-to-ellipse loft failed. "
    << "This is a smooth transition and should not trigger mixed connectivity.";
}

//=================================================================================================
// Test: Loft from circle to hexagon - sharp corners transition
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToHexagonLoft)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      aHexCenter(0, 0, 100);
  TopoDS_Wire aHexWire = MakePolygonalWire(aHexCenter, aNormal, 50.0, 6);
  ASSERT_FALSE(aHexWire.IsNull()) << "Failed to create hexagonal wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aHexWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Circle to hexagon creates transitional geometry
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on circle-to-hexagon loft failed. "
                                    << "This may be affected by the mixed connectivity regression.";
}

//=================================================================================================
// Test: Loft from circle to square - 4 corners, most problematic case
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToSquareLoft)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      aSquareCenter(0, 0, 100);
  TopoDS_Wire aSquareWire = MakeRectangularWire(aSquareCenter, aNormal, 80.0, 80.0);
  ASSERT_FALSE(aSquareWire.IsNull()) << "Failed to create square wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aSquareWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Circle to square is similar to circle to rectangle
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on circle-to-square loft failed. "
                                    << "This is a regression from commit 44be1230391.";
}

//=================================================================================================
// Test: Loft from ellipse to rectangle - both have different aspect ratios
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_EllipseToRectangleLoft)
{
  gp_Dir aNormal(0, 0, 1);

  gp_Pnt      anEllipseCenter(0, 0, 0);
  TopoDS_Wire anEllipseWire = MakeEllipticalWire(anEllipseCenter, aNormal, 60.0, 30.0);
  ASSERT_FALSE(anEllipseWire.IsNull()) << "Failed to create elliptical wire";

  gp_Pnt      aRectCenter(0, 0, 100);
  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, 100.0, 50.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(anEllipseWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on ellipse-to-rectangle loft failed. "
                                    << "This may be affected by the mixed connectivity regression.";
}

//=================================================================================================
// Test: Loft with three sections - circle, ellipse, rectangle
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_ThreeSectionLoft)
{
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(gp_Pnt(0, 0, 0), aNormal, 40.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  TopoDS_Wire anEllipseWire = MakeEllipticalWire(gp_Pnt(0, 0, 50), aNormal, 50.0, 35.0);
  ASSERT_FALSE(anEllipseWire.IsNull()) << "Failed to create elliptical wire";

  TopoDS_Wire aRectWire = MakeRectangularWire(gp_Pnt(0, 0, 100), aNormal, 80.0, 60.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(anEllipseWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone())
    << "ThickSolid on three-section loft failed. "
    << "Complex multi-section lofts are prone to mixed connectivity issues.";
}

//=================================================================================================
// Test: Ruled loft from circle to rectangle (should be less problematic)
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangleLoft_Ruled)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      aRectCenter(0, 0, 100);
  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, 80.0, 60.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  // Use ruled mode (isRuled = true)
  BRepOffsetAPI_ThruSections aLoftMaker(true, true);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create ruled loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();
  ASSERT_FALSE(aLoftShape.IsNull()) << "Loft shape is null";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Ruled lofts produce different surface types and may behave differently
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on ruled circle-to-rectangle loft failed.";
}

//=================================================================================================
// Test: Small offset value - edge case for tolerance
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangleLoft_SmallOffset)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      aRectCenter(0, 0, 100);
  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, 80.0, 60.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();

  // Try with a very small offset
  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   0.5, // small offset
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone())
    << "ThickSolid with small offset failed on circle-to-rectangle loft.";
}

//=================================================================================================
// Test: Large offset value - stress test
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangleLoft_LargeOffset)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      aRectCenter(0, 0, 100);
  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, 80.0, 60.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();

  // Try with a larger offset
  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   10.0, // large offset
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone())
    << "ThickSolid with large offset failed on circle-to-rectangle loft.";
}

//=================================================================================================
// Test: Negative offset (inward thickness)
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangleLoft_NegativeOffset)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      aRectCenter(0, 0, 100);
  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, 80.0, 60.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();

  // Try with negative offset (inward)
  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   -2.0, // negative offset
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone())
    << "ThickSolid with negative offset failed on circle-to-rectangle loft.";
}

//=================================================================================================
// Test: Cylinder thickness - baseline for analytic surfaces (should always work)
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_Cylinder_Baseline)
{
  BRepPrimAPI_MakeCylinder aCylMaker(50.0, 100.0);
  TopoDS_Shape             aCylinder = aCylMaker.Shape();
  ASSERT_FALSE(aCylinder.IsNull()) << "Failed to create cylinder";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aCylinder,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Analytic surfaces should always work
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on cylinder failed - this is unexpected.";

  if (aThickMaker.IsDone())
  {
    BRepCheck_Analyzer aChecker(aThickMaker.Shape());
    EXPECT_TRUE(aChecker.IsValid()) << "Thick cylinder is not valid";
  }
}

//=================================================================================================
// Test: Sphere thickness - baseline for analytic surfaces
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_Sphere_Baseline)
{
  BRepPrimAPI_MakeSphere aSphereMaker(50.0);
  TopoDS_Shape           aSphere = aSphereMaker.Shape();
  ASSERT_FALSE(aSphere.IsNull()) << "Failed to create sphere";

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aSphere,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on sphere failed - this is unexpected.";

  if (aThickMaker.IsDone())
  {
    BRepCheck_Analyzer aChecker(aThickMaker.Shape());
    EXPECT_TRUE(aChecker.IsValid()) << "Thick sphere is not valid";
  }
}

//=================================================================================================
// Test: Fused box and cylinder - mixed analytic surfaces
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_FusedBoxCylinder)
{
  BRepPrimAPI_MakeBox aBoxMaker(100.0, 100.0, 50.0);
  TopoDS_Shape        aBox = aBoxMaker.Shape();
  ASSERT_FALSE(aBox.IsNull()) << "Failed to create box";

  BRepPrimAPI_MakeCylinder aCylMaker(gp_Ax2(gp_Pnt(50, 50, 50), gp_Dir(0, 0, 1)), 30.0, 50.0);
  TopoDS_Shape             aCyl = aCylMaker.Shape();
  ASSERT_FALSE(aCyl.IsNull()) << "Failed to create cylinder";

  BRepAlgoAPI_Fuse aFuser(aBox, aCyl);
  ASSERT_TRUE(aFuser.IsDone()) << "Failed to fuse shapes";

  TopoDS_Shape aFusedShape = aFuser.Shape();

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aFusedShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Fused analytic surfaces should work
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on fused box+cylinder failed.";
}

//=================================================================================================
// Test: Very thin loft (small height) - edge case
// This tests that the algorithm doesn't crash on very thin lofts where edges may not
// have valid PCurves on all faces.
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangle_ThinLoft)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  // Very small height - tests edge case behavior
  gp_Pnt      aRectCenter(0, 0, 10);
  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, 80.0, 60.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create thin loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  // The operation may or may not succeed on very thin geometry,
  // but it must not crash
  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   1.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // We don't require IsDone() to be true for very thin lofts,
  // but the algorithm must not crash. Shape validity is not guaranteed
  // for extreme edge cases like very thin geometry.
  // The primary goal of this test is to verify no crash occurs.
  (void)aThickMaker.IsDone(); // Suppress unused warning
}

//=================================================================================================
// Test: Tall loft (large height) - edge case
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToRectangle_TallLoft)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  // Very large height
  gp_Pnt      aRectCenter(0, 0, 500);
  TopoDS_Wire aRectWire = MakeRectangularWire(aRectCenter, aNormal, 80.0, 60.0);
  ASSERT_FALSE(aRectWire.IsNull()) << "Failed to create rectangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aRectWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create tall loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on tall circle-to-rectangle loft failed.";
}

//=================================================================================================
// Test: Circle to triangle - most extreme corner case (3 corners)
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToTriangleLoft)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      aTriCenter(0, 0, 100);
  TopoDS_Wire aTriWire = MakePolygonalWire(aTriCenter, aNormal, 60.0, 3);
  ASSERT_FALSE(aTriWire.IsNull()) << "Failed to create triangular wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(aTriWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Triangle has sharp 60-degree corners
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on circle-to-triangle loft failed. "
                                    << "Triangle corners create extreme curvature transitions.";
}

//=================================================================================================
// Test: Circle to octagon - many corners but more gradual
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ThickSolid_CircleToOctagonLoft)
{
  gp_Pnt aCircleCenter(0, 0, 0);
  gp_Dir aNormal(0, 0, 1);

  TopoDS_Wire aCircleWire = MakeCircularWire(aCircleCenter, aNormal, 50.0);
  ASSERT_FALSE(aCircleWire.IsNull()) << "Failed to create circular wire";

  gp_Pnt      anOctCenter(0, 0, 100);
  TopoDS_Wire anOctWire = MakePolygonalWire(anOctCenter, aNormal, 55.0, 8);
  ASSERT_FALSE(anOctWire.IsNull()) << "Failed to create octagonal wire";

  BRepOffsetAPI_ThruSections aLoftMaker(true, false);
  aLoftMaker.AddWire(aCircleWire);
  aLoftMaker.AddWire(anOctWire);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Failed to create loft";

  TopoDS_Shape aLoftShape = aLoftMaker.Shape();

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  BRepOffsetAPI_MakeThickSolid   aThickMaker;

  aThickMaker.MakeThickSolidByJoin(aLoftShape,
                                   aFacesToRemove,
                                   2.0,
                                   1.0e-3,
                                   BRepOffset_Skin,
                                   false,
                                   false,
                                   GeomAbs_Intersection);
  aThickMaker.Build();

  // Octagon is closer to a circle, corners are less sharp
  EXPECT_TRUE(aThickMaker.IsDone()) << "ThickSolid on circle-to-octagon loft failed.";
}

//! The part of a plate 5 thick whose outline is three circles R5 about (-15, 0), (15, 0) and (0, 30) joined by the
//! lines touching them, with a boss R5 10 high united on each corner about the same centre: the wall of a boss and the
//! round corner of the plate are one cylinder, which runs on tangent into the flat sides of the plate.
static TopoDS_Shape PlateWithBossesOnItsCorners(const bool thePushedBosses = false)
{
  const double R = 5.0;
  const gp_Pnt2d C[3] = {gp_Pnt2d(-15, 0), gp_Pnt2d(15, 0), gp_Pnt2d(0, 30)};
  BRepBuilderAPI_MakeWire aWire;
  for (int i = 0; i < 3; ++i)
  {
    const gp_Pnt2d a = C[i], b = C[(i + 1) % 3], c = C[(i + 2) % 3];
    const double   dx = b.X() - a.X(), dy = b.Y() - a.Y(), l = std::hypot(dx, dy);
    const gp_Pnt   p0(a.X() + R * dy / l, a.Y() - R * dx / l, 0), p1(b.X() + R * dy / l, b.Y() - R * dx / l, 0);
    aWire.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
    const double ex = c.X() - b.X(), ey = c.Y() - b.Y(), el = std::hypot(ex, ey);
    const gp_Pnt q(b.X() + R * ey / el, b.Y() - R * ex / el, 0);
    const gp_Circ aCirc(gp_Ax2(gp_Pnt(b.X(), b.Y(), 0), gp_Dir(0, 0, 1)), R);
    aWire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aCirc, p1, q, true).Value()).Edge());
  }
  TopoDS_Shape aBody =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(0, 0, 5)).Shape();
  for (int i = 0; i < 3; ++i)
  {
    // a boss pushed up from a circle, as a sketch makes it, or a primitive cylinder
    const gp_Circ      aRim(gp_Ax2(gp_Pnt(C[i].X(), C[i].Y(), 0), gp_Dir(0, 0, 1)), R);
    const TopoDS_Shape aBoss =
      thePushedBosses
        ? BRepPrimAPI_MakePrism(
            BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(aRim).Edge()).Wire()).Face(),
            gp_Vec(0, 0, 10))
            .Shape()
        : BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(C[i].X(), C[i].Y(), 0), gp_Dir(0, 0, 1)), R, 10).Shape();
    aBody = BRepAlgoAPI_Fuse(aBody, aBoss).Shape();
  }
  ShapeUpgrade_UnifySameDomain aUnify(aBody, true, true, false);
  aUnify.Build();
  return aUnify.Shape();
}

// A shell of the plate with bosses, opened at the top of each boss and then of two and three, 2 thick inward. The seam
// of a boss cuts the edge where it meets the plate, and the tube of the piece before the seam runs into the offset of
// the flat side beyond it; the seam of a corner cuts the edge its cylinder shares with the bottom in two. Red: the
// shell was not done (no face kept) or came out broken (5938.72 mm^3). The volumes are worked out by slices of the
// cavity and a Monte Carlo of 2e7 points (1278.95 +- 0.56 against 1278.8975 for one top opened).
TEST(BRepOffset_MakeOffsetTest, ThickSolid_PlateWithBossesSeamSplitsJunction)
{
  // the bosses pushed from circles too: the corner (15, 0) merged with its boss runs u over 2 pi + 0.4636, and the
  // intersection of its offset with the bottom's came as one chain cut at the period, of which one piece was kept -
  // the shell broken (6007.38 mm^3)
  for (const bool aPushed : {false, true})
  {
  const TopoDS_Shape aBody = PlateWithBossesOnItsCorners(aPushed);
  NCollection_List<TopoDS_Shape> aTops;
  for (TopExp_Explorer anExp(aBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    if (BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).GetType() == GeomAbs_Plane
        && std::abs(aProps.CentreOfMass().Z() - 10.0) < 1.e-6)
    {
      aTops.Append(anExp.Current());
    }
  }
  ASSERT_EQ(aTops.Extent(), 3) << "the tops of the three bosses";
  const double aWant[3] = {4968.9498, 4912.4011, 4855.8524};
  NCollection_List<TopoDS_Shape> anOpened;
  int                            aCount = 0;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aTops); anIt.More(); anIt.Next())
  {
    anOpened.Append(anIt.Value());
    BRepOffsetAPI_MakeThickSolid aShell;
    aShell.MakeThickSolidByJoin(aBody, anOpened, -2.0, 1.e-3);
    ASSERT_TRUE(aShell.IsDone()) << aCount + 1 << " tops opened, pushed " << aPushed;
    EXPECT_TRUE(BRepCheck_Analyzer(aShell.Shape()).IsValid()) << aCount + 1 << " tops opened, pushed " << aPushed;
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aShell.Shape(), aProps);
    EXPECT_NEAR(aProps.Mass(), aWant[aCount], 1.e-3) << aCount + 1 << " tops opened, pushed " << aPushed;
    ++aCount;
  }
  }
}

//=================================================================================================
// The offset of a free-form rounding is told by its curvature: a quarter of a cylinder of radius 2
// laid as a B-spline is offset into its axis at -2.5 (Reversed: past the centre everywhere), not at
// -1 or -1.9, nor outward at +3.
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, CurvatureStatusOfAFreeFormRoundingTellsTheOffsetPastItsCentre)
{
  const occ::handle<Geom_CylindricalSurface> aCylinder =
    new Geom_CylindricalSurface(gp_Ax3(gp::XOY()), 2.0);
  const occ::handle<Geom_RectangularTrimmedSurface> aQuarter =
    new Geom_RectangularTrimmedSurface(aCylinder, 0.0, M_PI / 2.0, 0.0, 10.0);
  const occ::handle<Geom_BSplineSurface> aSpline = GeomConvert::SurfaceToBSplineSurface(aQuarter);
  ASSERT_FALSE(aSpline.IsNull());
  const TopoDS_Face aFace = BRepBuilderAPI_MakeFace(aSpline, 1.e-7);
  struct Row
  {
    double            Offset;
    BRepOffset_Status Status;
  };
  for (const Row& aRow : {Row{-1.0, BRepOffset_Good},
                          Row{-1.9, BRepOffset_Good},
                          Row{-2.5, BRepOffset_Reversed},
                          Row{3.0, BRepOffset_Good}})
  {
    EXPECT_EQ(BRepOffset::CurvatureStatus(aSpline, aRow.Offset, aFace), aRow.Status)
      << "offset " << aRow.Offset;
  }
}

//=================================================================================================
// The type of connection read at any parameter of a straight edge of a box is that of its middle:
// every edge of a box, at five parameters along it, convex.
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, ConnectTypeAtEveryParameterOfAStraightEdgeIsThatOfItsMiddle)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndAncestors(aBox, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  ASSERT_EQ(anEdgeFaces.Extent(), 12);
  for (int anIndex = 1; anIndex <= anEdgeFaces.Extent(); ++anIndex)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeFaces.FindKey(anIndex));
    const TopoDS_Face& aF1    = TopoDS::Face(anEdgeFaces(anIndex).First());
    const TopoDS_Face& aF2    = TopoDS::Face(anEdgeFaces(anIndex).Last());
    const ChFiDS_TypeOfConcavity aMiddle = ChFi3d::DefineConnectType(anEdge, aF1, aF2, 1.e-6, false);
    EXPECT_EQ(aMiddle, ChFiDS_Convex) << "edge " << anIndex;
    double aFirst = 0.0, aLast = 0.0;
    BRep_Tool::Range(anEdge, aFirst, aLast);
    for (const double aShare : {0.0, 0.1, 0.5, 0.9, 1.0})
    {
      EXPECT_EQ(ChFi3d::DefineConnectTypeAt(anEdge,
                                            aF1,
                                            aF2,
                                            1.e-6,
                                            false,
                                            aFirst + aShare * (aLast - aFirst)),
                aMiddle)
        << "edge " << anIndex << " at " << aShare;
    }
  }
}

//=================================================================================================
// An offset by arcs lands the same body whatever the addresses of the shapes it is given: a box of
// 20 with its edges rounded R2, built anew each run and every earlier run kept alive (so its shapes
// stand at other addresses), offset 1 by arcs five times, holds one volume to 1e-9 of it; a map
// hashing the addresses would order the offsets differently each run.
//=================================================================================================

TEST(BRepOffset_MakeOffsetTest, AnOffsetByArcsLandsTheSameBodyWhateverTheAddressesOfItsShapes)
{
  double                    aFirstVolume = -1.0;
  std::vector<TopoDS_Shape> aKept;
  for (int aRun = 0; aRun < 5; ++aRun)
  {
    const TopoDS_Shape       aBox = BRepPrimAPI_MakeBox(20.0, 20.0, 20.0).Shape();
    BRepFilletAPI_MakeFillet aFillet(aBox);
    for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      aFillet.Add(2.0, TopoDS::Edge(anExp.Current()));
    }
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone());
    aKept.push_back(aFillet.Shape());
    BRepOffset_MakeOffset anOffset;
    anOffset.Initialize(aFillet.Shape(), 1.0, 1.e-7, BRepOffset_Skin, false, false, GeomAbs_Arc);
    anOffset.MakeOffsetShape();
    ASSERT_TRUE(anOffset.IsDone()) << "run " << aRun << ", error " << anOffset.Error();
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(anOffset.Shape(), aProps);
    const double aVolume = std::abs(aProps.Mass());
    if (aFirstVolume < 0.0)
    {
      aFirstVolume = aVolume;
    }
    EXPECT_NEAR(aVolume, aFirstVolume, 1.e-9 * aFirstVolume) << "run " << aRun;
  }
}

// The normals of a split and of the face it is a split of: two planes agree within the angle as
// they did; a split of a cylindrical face agrees with the face, and not with the face reversed.
TEST(BRepOffset_MakeOffsetTest, NormalsOfASplitOfACurvedFaceAgreeWithItsFace)
{
  const occ::handle<Geom_CylindricalSurface> aCylinder =
    new Geom_CylindricalSurface(gp_Ax3(gp::XOY()), 5.0);
  const TopoDS_Face aWhole = BRepBuilderAPI_MakeFace(aCylinder, 0.0, M_PI, 0.0, 10.0, 1.e-7).Face();
  const TopoDS_Face aSplit = BRepBuilderAPI_MakeFace(aCylinder, 0.5, 1.5, 2.0, 4.0, 1.e-7).Face();
  EXPECT_TRUE(BRepOffset_Tool::CheckPlanesNormals(aSplit, aWhole));
  EXPECT_FALSE(BRepOffset_Tool::CheckPlanesNormals(aSplit, TopoDS::Face(aWhole.Reversed())));
  const occ::handle<Geom_Plane> aPlane = new Geom_Plane(gp::XOY());
  const TopoDS_Face             aBig   = BRepBuilderAPI_MakeFace(aPlane, 0.0, 10.0, 0.0, 10.0, 1.e-7).Face();
  const TopoDS_Face             aSmall = BRepBuilderAPI_MakeFace(aPlane, 1.0, 2.0, 1.0, 2.0, 1.e-7).Face();
  EXPECT_TRUE(BRepOffset_Tool::CheckPlanesNormals(aSmall, aBig));
  EXPECT_FALSE(BRepOffset_Tool::CheckPlanesNormals(aSmall, TopoDS::Face(aBig.Reversed())));
}

// The full mode on a curved body (SetCompleteOnCurved): a box of 10 with one upright edge rounded R3
// offset 2 inward is the box of 6 standing 2 in from each face with its edge rounded R1, built by
// the shells of the full mode, not by the quilt it falls back on: 6 (36 - (1 - pi/4)).
TEST(BRepOffset_MakeOffsetTest, AnOffsetOfARoundedBoxInTheFullModeOnCurvedFacesIsItsErosion)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  TopoDS_Edge        anUpright;
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More() && anUpright.IsNull(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(anEdge, aV1, aV2);
    const gp_Pnt aP1 = BRep_Tool::Pnt(aV1), aP2 = BRep_Tool::Pnt(aV2);
    if (std::abs(aP1.X() - 10.0) < 1.e-9 && std::abs(aP2.X() - 10.0) < 1.e-9 && std::abs(aP1.Y() - 10.0) < 1.e-9
        && std::abs(aP2.Y() - 10.0) < 1.e-9)
    {
      anUpright = anEdge;
    }
  }
  ASSERT_FALSE(anUpright.IsNull());
  BRepFilletAPI_MakeFillet aRound(aBox);
  aRound.Add(3.0, anUpright);
  aRound.Build();
  ASSERT_TRUE(aRound.IsDone());
  BRepOffset_MakeOffset anOffset;
  anOffset.Initialize(aRound.Shape(), -2.0, 1.e-4, BRepOffset_Skin, true, false, GeomAbs_Intersection);
  anOffset.SetCompleteOnCurved(true);
  anOffset.MakeOffsetShape();
  ASSERT_TRUE(anOffset.IsDone());
  const TopoDS_Shape& aShrunk = anOffset.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aShrunk).IsValid());
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(aShrunk, aProps);
  EXPECT_NEAR(std::abs(aProps.Mass()), 6.0 * (36.0 - (1.0 - M_PI / 4.0)), 1.e-4);
}

// Reported behaviour: a cylinder opened at its end and walled 2 failed inside the kernel. A cylinder
// of R5, 20 tall, its top removed: walled 2 inward it holds pi (25 * 20 - 9 * 18), outward
// pi (49 * 22 - 25 * 20), each sound.
TEST(BRepOffset_MakeOffsetTest, ACylinderOpenedAtAnEndIsWalledInwardAndOutward)
{
  const TopoDS_Shape aRod = BRepPrimAPI_MakeCylinder(5.0, 20.0).Shape();
  TopoDS_Face        aTop;
  for (TopExp_Explorer anExp(aRod, TopAbs_FACE); anExp.More() && aTop.IsNull(); anExp.Next())
  {
    BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
    if (aSurface.GetType() == GeomAbs_Plane && std::abs(aSurface.Plane().Location().Z() - 20.0) < 1.e-9)
    {
      aTop = TopoDS::Face(anExp.Current());
    }
  }
  ASSERT_FALSE(aTop.IsNull());
  NCollection_List<TopoDS_Shape> anOpen;
  anOpen.Append(aTop);
  for (const double aWall : {-2.0, 2.0})
  {
    BRepOffsetAPI_MakeThickSolid aThick;
    aThick.MakeThickSolidByJoin(aRod, anOpen, aWall, 1.e-3, BRepOffset_Skin, true, false, GeomAbs_Intersection);
    aThick.Build();
    ASSERT_TRUE(aThick.IsDone()) << "wall " << aWall;
    EXPECT_TRUE(BRepCheck_Analyzer(aThick.Shape()).IsValid()) << "wall " << aWall;
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aThick.Shape(), aProps);
    const double aWant = aWall < 0.0 ? M_PI * (25.0 * 20.0 - 9.0 * 18.0) : M_PI * (49.0 * 22.0 - 25.0 * 20.0);
    EXPECT_NEAR(aProps.Mass(), aWant, 1.e-4) << "wall " << aWall;
  }
}

// An outline of six convex corners rounded R1 and two concave ones R3, 12 high, its foot bevelled
// 1: the roundings a wall of 2 inward swallows taken off with the patches of the bevel beside them,
// the closed faces cut in three, the copy offset by -2 in the full mode on curved faces, every
// image of its top held at its place - as a wall builds it. The bevel, narrower than the wall next
// to the concave corners, leaves edges of splits no trimmed edge is known by; such an edge is its
// own untrimmed edge, and the offset is done, sound, and walled inside the body.
TEST(BRepOffset_MakeOffsetTest,
     AnOffsetOfAnOutlineBevelledNarrowerThanItsWallIsDoneSoundAndInsideTheBody)
{
  BRepBuilderAPI_MakePolygon anOutline;
  for (const gp_Pnt& aCorner : {gp_Pnt(0, 0, 0),
                                gp_Pnt(40, 0, 0),
                                gp_Pnt(40, 10, 0),
                                gp_Pnt(30, 10, 0),
                                gp_Pnt(30, 25, 0),
                                gp_Pnt(15, 25, 0),
                                gp_Pnt(15, 15, 0),
                                gp_Pnt(0, 15, 0)})
  {
    anOutline.Add(aCorner);
  }
  anOutline.Close();
  TopoDS_Shape aBody =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(anOutline.Wire()).Face(), gp_Vec(0, 0, 12))
      .Shape();
  BRepFilletAPI_MakeFillet anUprights(aBody);
  for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    const gp_Pnt       aFrom  = BRep_Tool::Pnt(TopExp::FirstVertex(anEdge));
    const gp_Pnt       aTo    = BRep_Tool::Pnt(TopExp::LastVertex(anEdge));
    if (std::abs(aFrom.X() - aTo.X()) < 1e-9 && std::abs(aFrom.Y() - aTo.Y()) < 1e-9)
    {
      const bool isConcave =
        (std::abs(aFrom.X() - 30) < 1e-9 && std::abs(aFrom.Y() - 10) < 1e-9)
        || (std::abs(aFrom.X() - 15) < 1e-9 && std::abs(aFrom.Y() - 15) < 1e-9);
      anUprights.Add(isConcave ? 3.0 : 1.0, anEdge);
    }
  }
  anUprights.Build();
  ASSERT_TRUE(anUprights.IsDone());
  aBody = anUprights.Shape();
  BRepFilletAPI_MakeChamfer aFoot(aBody);
  for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    if (std::abs(aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter())).Z()) < 1e-9)
    {
      aFoot.Add(1.0, TopoDS::Edge(anExp.Current()));
    }
  }
  aFoot.Build();
  ASSERT_TRUE(aFoot.IsDone());
  aBody = aFoot.Shape();
  // the roundings the wall swallows: the convex uprights R1
  NCollection_List<TopoDS_Shape> aRounds;
  TopoDS_Face                    aTop;
  for (TopExp_Explorer anExp(aBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face&  aFace = TopoDS::Face(anExp.Current());
    BRepAdaptor_Surface aSurface(aFace);
    if (aSurface.GetType() == GeomAbs_Cylinder && aSurface.Cylinder().Radius() < 1.5)
    {
      aRounds.Append(aFace);
    }
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(aFace, aProps);
    if (aSurface.GetType() == GeomAbs_Plane && std::abs(aProps.CentreOfMass().Z() - 12.0) < 1e-9)
    {
      aTop = aFace;
    }
  }
  ASSERT_FALSE(aTop.IsNull());
  // the patches of the bevel at the corners the roundings leave go with them: a curved face,
  // neither a plane nor a cylinder, beside a rounding taken off (the wall's own choice)
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndAncestors(aBody, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  NCollection_List<TopoDS_Shape> aPatches;
  for (TopExp_Explorer anExp(aBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const GeomAbs_SurfaceType aKind = BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).GetType();
    if (aKind == GeomAbs_Plane || aKind == GeomAbs_Cylinder)
    {
      continue;
    }
    bool isBeside = false;
    for (TopExp_Explorer anEdge(anExp.Current(), TopAbs_EDGE); anEdge.More() && !isBeside;
         anEdge.Next())
    {
      for (const TopoDS_Shape& aNext : anEdgeFaces.FindFromKey(anEdge.Current()))
      {
        for (const TopoDS_Shape& aRound : aRounds)
        {
          isBeside = isBeside || aNext.IsSame(aRound);
        }
      }
    }
    if (isBeside)
    {
      aPatches.Append(anExp.Current());
    }
  }
  aRounds.Append(aPatches);
  BRepAlgoAPI_Defeaturing aPlain;
  aPlain.SetShape(aBody);
  aPlain.AddFacesToRemove(aRounds);
  aPlain.Build();
  ASSERT_TRUE(aPlain.IsDone());
  ASSERT_FALSE(aPlain.HasWarnings()) << "the roundings were not taken off";
  // the closed faces cut in three, as the wall cuts them, so that no seam lies on an edge
  ShapeUpgrade_ShapeDivideClosed aDivide(aPlain.Shape());
  aDivide.SetNbSplitPoints(2);
  aDivide.Perform();
  const TopoDS_Shape    aPlainCut = aDivide.Result().IsNull() ? aPlain.Shape() : aDivide.Result();
  BRepOffset_MakeOffset aCopy;
  aCopy.Initialize(aPlainCut, -2.0, 1.e-3, BRepOffset_Skin, true, false, GeomAbs_Intersection);
  aCopy.SetCompleteOnCurved(true);
  // every image of the top held at its place
  for (TopExp_Explorer anExp(aPlainCut, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
    if (aSurface.GetType() == GeomAbs_Plane && std::abs(aProps.CentreOfMass().Z() - 12.0) < 1e-9)
    {
      aCopy.SetOffsetOnFace(TopoDS::Face(anExp.Current()), 0.0);
    }
  }
  ASSERT_NO_THROW(aCopy.MakeOffsetShape());
  EXPECT_TRUE(aCopy.IsDone()) << "the offset is not done, error " << aCopy.Error();
  if (aCopy.IsDone() && !aCopy.Shape().IsNull())
  {
    EXPECT_TRUE(BRepCheck_Analyzer(aCopy.Shape()).IsValid()) << "the offset done is not sound";
    GProp_GProps aBefore, anAfter;
    BRepGProp::VolumeProperties(aPlainCut, aBefore);
    BRepGProp::VolumeProperties(aCopy.Shape(), anAfter);
    EXPECT_LT(std::abs(anAfter.Mass()), aBefore.Mass()) << "the offset inward grew the body";
  }
}

// A boss R8 on the long side of a plate 60 x 40 x 10, the two offset together by arcs 1 outward,
// wherever the seam of the boss stands. The seam cuts the round edge at the bottom in two, and the
// section of the two offsets comes whole for each half: kept twice, it left no shell to build.
TEST(BRepOffset_MakeOffsetTest, AnOffsetByArcsOfABossOnTheSideIsTheSameWhereverItsSeamStands)
{
  for (int aTurn = 0; aTurn < 360; aTurn += 45)
  {
    SCOPED_TRACE(testing::Message() << "the seam at " << aTurn);
    const double                 anAngle = aTurn * M_PI / 180.0;
    const gp_Ax2                 anAxis(gp_Pnt(30.0, 40.0, 0.0),
                                        gp::DZ(),
                                        gp_Dir(std::cos(anAngle), std::sin(anAngle), 0.0));
    BRepAlgoAPI_Fuse             aFuse(BRepPrimAPI_MakeBox(60.0, 40.0, 10.0).Shape(),
                                       BRepPrimAPI_MakeCylinder(anAxis, 8.0, 20.0).Shape());
    ShapeUpgrade_UnifySameDomain aUnify(aFuse.Shape(), true, true, false);
    aUnify.Build();
    BRepOffsetAPI_MakeOffsetShape aMaker;
    aMaker.PerformByJoin(aUnify.Shape(), 1.0, 1.e-3, BRepOffset_Skin, false, false, GeomAbs_Arc);
    ASSERT_TRUE(aMaker.IsDone());
    ASSERT_FALSE(aMaker.Shape().IsNull());
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aMaker.Shape(), aProps, 1.e-7);
    EXPECT_NEAR(aProps.Mass(), 34995.895, 1.e-2);
  }
}
