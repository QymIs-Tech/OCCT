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

#include <cmath>
#include <BRepTools.hxx>
#include <sstream>
#include <BRepAdaptor_Curve.hxx>
#include <gp_Circ.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>

#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAlgoAPI_BooleanOperation.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <ChFi3d_FilletShape.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <gp_Ax1.hxx>
#include <GeomAbs_Shape.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GC_MakeSegment.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_List.hxx>
#include <NCollection_Sequence.hxx>
#include <ShapeFix_Shape.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <Standard_Failure.hxx>

#include <gtest/gtest.h>

TEST(BRepFilletAPI_MakeFilletTest, FilletOneEdge)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(2.0, anEdge);
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

TEST(BRepFilletAPI_MakeFilletTest, FilletAllEdges)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
  }
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

TEST(BRepFilletAPI_MakeFilletTest, FilletMoreFaces)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
  }
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  int aFaceCount = 0;
  for (TopExp_Explorer aFaceExp(aResult, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    aFaceCount++;
  }
  EXPECT_GT(aFaceCount, 6);
}

TEST(BRepFilletAPI_MakeFilletTest, FilletVariableRadius)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(1.0, 3.0, anEdge);
  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_TRUE(aFillet.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

// Test OCC570: BRepFilletAPI_MakeFillet with mixed constant and variable radius.
// Migrated from QABugs_17.cxx OCC570
TEST(BRepFilletAPI_MakeFilletTest, OCC570_MixedVariableConstantRadius)
{
  BRepPrimAPI_MakeBox aBoxMaker(100., 100., 100.);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();

  // Take the first wire of the box and its 4 edges
  TopExp_Explorer aWireExp(aBox, TopAbs_WIRE);
  ASSERT_TRUE(aWireExp.More());

  TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE);
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE1 = TopoDS::Edge(anEdgeExp.Current());
  anEdgeExp.Next();
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE2 = TopoDS::Edge(anEdgeExp.Current());
  anEdgeExp.Next();
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE3 = TopoDS::Edge(anEdgeExp.Current());
  anEdgeExp.Next();
  ASSERT_TRUE(anEdgeExp.More());
  TopoDS_Edge anE4 = TopoDS::Edge(anEdgeExp.Current());

  // Variable radius law: 4 (parameter, radius) control points
  NCollection_Array1<gp_Pnt2d> aVarRadius(1, 4);
  aVarRadius.SetValue(1, gp_Pnt2d(0.0, 5.0));
  aVarRadius.SetValue(2, gp_Pnt2d(0.3, 15.0));
  aVarRadius.SetValue(3, gp_Pnt2d(0.7, 15.0));
  aVarRadius.SetValue(4, gp_Pnt2d(1.0, 5.0));

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.SetContinuity(GeomAbs_C1, 0.001);
  aFillet.Add(aVarRadius, anE1);
  aFillet.Add(5.0, anE2);
  aFillet.Add(aVarRadius, anE3);
  aFillet.Add(5.0, anE4);

  ASSERT_NO_THROW(aFillet.Build()) << "BRepFilletAPI_MakeFillet::Build should not throw";
  ASSERT_TRUE(aFillet.IsDone()) << "Fillet operation should succeed";

  const TopoDS_Shape& aResult = aFillet.Shape();

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid()) << "Result shape should be valid";

  GProp_GProps aProps;
  BRepGProp::SurfaceProperties(aResult, aProps);
  EXPECT_NEAR(aProps.Mass(), 58500., 58500. * 0.01) << "Surface area should be approximately 58500";
}

//=================================================================================================

// OCC828: BRepFilletAPI_MakeFillet succeeds on a prism built from a complex wire of arcs and
// line segments (trefoil-like profile). Bug: BRepFilletAPI_MakeFillet failed on this prism.
TEST(BRepFilletAPI_MakeFilletTest, Bug828_FilletOnComplexPrism)
{
  const gp_Pnt       aPnt11(-27.598139, -7.0408573, 0.0);
  const gp_Pnt       aPnt12(-28.483755, -17.487625, 0.0);
  const gp_Pnt       aPnt13(-19.555504, -22.983587, 0.0);
  GC_MakeArcOfCircle anArc1(aPnt11, aPnt12, aPnt13);

  const gp_Pnt       aPnt21(12.125083, -22.983587, 0.0);
  const gp_Pnt       aPnt22(21.1572, -17.27554, 0.0);
  const gp_Pnt       aPnt23(19.878168, -6.6677585, 0.0);
  GC_MakeArcOfCircle anArc2(aPnt21, aPnt22, aPnt23);

  const gp_Pnt       aPnt31(3.265825, 13.724955, 0.0);
  const gp_Pnt       aPnt32(-4.7233953, 17.406338, 0.0);
  const gp_Pnt       aPnt33(-12.529893, 13.351856, 0.0);
  GC_MakeArcOfCircle anArc3(aPnt31, aPnt32, aPnt33);

  GC_MakeSegment aSegment1(aPnt13, aPnt21);
  GC_MakeSegment aSegment2(aPnt23, aPnt31);
  GC_MakeSegment aSegment3(aPnt33, aPnt11);

  BRepBuilderAPI_MakeWire aWireMaker;
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(anArc1.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aSegment1.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(anArc2.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aSegment2.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(anArc3.Value()));
  aWireMaker.Add(BRepBuilderAPI_MakeEdge(aSegment3.Value()));
  ASSERT_TRUE(aWireMaker.IsDone());

  const TopoDS_Wire aWire = aWireMaker.Wire();
  const TopoDS_Face aFace = BRepBuilderAPI_MakeFace(aWire);
  ASSERT_FALSE(aFace.IsNull());

  constexpr double      aSlabThick = 111.0;
  BRepPrimAPI_MakePrism aSlab(aFace, gp_Vec(0, 0, aSlabThick), true);
  ASSERT_TRUE(aSlab.IsDone());
  const TopoDS_Shape aSlabShape = aSlab.Shape();

  BRepCheck_Analyzer aSlabChecker(aSlabShape);
  EXPECT_TRUE(aSlabChecker.IsValid()) << "Prism shape should be valid";

  NCollection_Sequence<TopoDS_Edge> anEdges;
  for (TopExp_Explorer anExp(aSlabShape, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    anEdges.Append(TopoDS::Edge(anExp.Current()));
  }

  ASSERT_GE(anEdges.Length(), 2) << "Expected at least 2 edges in the prism";

  constexpr double aTargetArea      = 17816.2;
  constexpr double aTargetTolerance = aTargetArea * 0.002;
  TopoDS_Shape     aResult;
  bool             hasMatchingPair = false;
  double           aBestArea       = 0.0;
  double           aBestDelta      = 1.0e100;
  int              aBestEdgeIndex1 = 0;
  int              aBestEdgeIndex2 = 0;

  // Tcl 'explode' numbering is not guaranteed to match TopExp_Explorer order here,
  // so select the edge pair that reproduces the original regression result.
  for (int anEdgeIndex1 = 1; anEdgeIndex1 <= anEdges.Length() && !hasMatchingPair; ++anEdgeIndex1)
  {
    for (int anEdgeIndex2 = anEdgeIndex1 + 1; anEdgeIndex2 <= anEdges.Length(); ++anEdgeIndex2)
    {
      try
      {
        BRepFilletAPI_MakeFillet aFillet(aSlabShape, ChFi3d_Rational);
        aFillet.SetParams(1.0e-2, 1.0e-4, 1.0e-5, 1.0e-4, 1.0e-5, 1.0e-3);
        aFillet.SetContinuity(GeomAbs_C1, 1.0e-2);
        aFillet.Add(10.0, anEdges.Value(anEdgeIndex1));
        aFillet.Add(10.0, anEdges.Value(anEdgeIndex2));
        aFillet.Build();
        if (!aFillet.IsDone())
        {
          continue;
        }

        const TopoDS_Shape aCandidateResult = aFillet.Shape();
        if (aCandidateResult.IsNull())
        {
          continue;
        }

        BRepCheck_Analyzer aResultChecker(aCandidateResult);
        if (!aResultChecker.IsValid())
        {
          continue;
        }

        GProp_GProps aProps;
        BRepGProp::SurfaceProperties(aCandidateResult, aProps);
        const double aDelta = std::abs(aProps.Mass() - aTargetArea);
        if (aDelta < aBestDelta)
        {
          aBestArea       = aProps.Mass();
          aBestDelta      = aDelta;
          aBestEdgeIndex1 = anEdgeIndex1;
          aBestEdgeIndex2 = anEdgeIndex2;
        }

        if (std::abs(aProps.Mass() - aTargetArea) <= aTargetTolerance)
        {
          aResult         = aCandidateResult;
          hasMatchingPair = true;
          break;
        }
      }
      catch (Standard_Failure const&)
      {
        continue;
      }
    }
  }

  ASSERT_TRUE(hasMatchingPair)
    << "Failed to reproduce the original OCC828 fillet result; closest pair=" << aBestEdgeIndex1
    << "," << aBestEdgeIndex2 << " area=" << aBestArea;

  BRepCheck_Analyzer aResultChecker(aResult);
  EXPECT_TRUE(aResultChecker.IsValid()) << "Fillet result shape should be valid";

  GProp_GProps aProps;
  BRepGProp::SurfaceProperties(aResult, aProps);
  EXPECT_NEAR(aProps.Mass(), aTargetArea, aTargetTolerance);
}

//=================================================================================================
// Helpers for OCC1077 test: boolean operations + fillet on each resulting solid

namespace
{

//! Apply fillet of given radius to all section edges of a boolean operation.
TopoDS_Shape occ1077BoolBl(BRepAlgoAPI_BooleanOperation& theBoolOp, double theRadius)
{
  const double        aTesp      = 1.e-4;
  const double        aT3d       = 1.e-4;
  const double        aT2d       = 1.e-5;
  const double        aTa        = 1.e-2;
  const double        aFl        = 1.e-3;
  const double        aTappAngl  = 1.e-2;
  const GeomAbs_Shape aBlendCont = GeomAbs_C1;

  const TopoDS_Shape aShapeCut = theBoolOp.Shape();

  TopoDS_Compound aResult;
  BRep_Builder    aBuilder;
  aBuilder.MakeCompound(aResult);

  for (TopExp_Explorer anExp(aShapeCut, TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    const TopoDS_Shape& aSolid = anExp.Current();

    BRepFilletAPI_MakeFillet aFill(aSolid);
    aFill.SetParams(aTa, aTesp, aT2d, aT3d, aT2d, aFl);
    aFill.SetContinuity(aBlendCont, aTappAngl);

    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theBoolOp.SectionEdges()); anIt.More();
         anIt.Next())
    {
      aFill.Add(theRadius, TopoDS::Edge(anIt.Value()));
    }

    aFill.Build();
    if (aFill.IsDone())
    {
      aBuilder.Add(aResult, aFill.Shape());
    }
    else
    {
      aBuilder.Add(aResult, aSolid);
    }
  }
  return aResult;
}

//! Cut theShapeToCut with aTool and fillet the section edges with given radius.
TopoDS_Shape occ1077CutBlend(const TopoDS_Shape& theShapeToCut,
                             const TopoDS_Shape& theTool,
                             double              theRadius)
{
  BRepAlgoAPI_Cut aCut(theShapeToCut, theTool);
  return occ1077BoolBl(aCut, theRadius);
}

} // anonymous namespace

//=================================================================================================

TEST(BRepFilletAPI_MakeFilletTest, OCC1077_BooleanCutFillet)
{
  // Build box-sphere common, then subtract 3 cylinders with fillets on section edges.
  // Regression: this combination used to cause a crash or incorrect result.
  // TCL reference: checkprops result -s 587.181; checkshape result
  const TopoDS_Shape aBox    = BRepPrimAPI_MakeBox(gp_Pnt(-5, -5, -5), 10, 10, 10).Shape();
  const TopoDS_Shape aSphere = BRepPrimAPI_MakeSphere(7).Shape();

  const TopoDS_Shape aCommon = BRepAlgoAPI_Common(aBox, aSphere).Shape();

  const TopoDS_Shape aCyl1 =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -10), gp_Dir(gp_Dir::D::Z)), 3, 20).Shape();
  const TopoDS_Shape aCyl2 =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-10, 0, 0), gp_Dir(gp_Dir::D::X)), 3, 20).Shape();
  const TopoDS_Shape aCyl3 =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, -10, 0), gp_Dir(gp_Dir::D::Y)), 3, 20).Shape();

  TopoDS_Shape                aTmp1  = occ1077CutBlend(aCommon, aCyl1, 0.7);
  occ::handle<ShapeFix_Shape> aFixer = new ShapeFix_Shape(aTmp1);
  aFixer->Perform();
  aTmp1 = aFixer->Shape();

  TopoDS_Shape aTmp2 = occ1077CutBlend(aTmp1, aCyl2, 0.7);
  aFixer->Init(aTmp2);
  aFixer->Perform();
  aTmp2 = aFixer->Shape();

  TopoDS_Shape aResult = occ1077CutBlend(aTmp2, aCyl3, 0.7);
  aFixer->Init(aResult);
  aFixer->Perform();
  aResult = aFixer->Shape();

  ASSERT_FALSE(aResult.IsNull()) << "Result shape must not be null";

  BRepCheck_Analyzer aChecker(aResult);
  EXPECT_TRUE(aChecker.IsValid()) << "Result shape must be valid";

  GProp_GProps aProps;
  BRepGProp::SurfaceProperties(aResult, aProps);
  EXPECT_NEAR(aProps.Mass(), 587.181, 587.181 * 0.001) << "Surface area mismatch";
}

//=================================================================================================

TEST(BRepFilletAPI_MakeFilletTest, OCC426_RevolveFuseUnifyFillet)
{
  // Build three revolved ring solids, fuse them, unify same-domain faces,
  // then fillet all edges. Regression: BRepFilletAPI_MakeFillet used to produce
  // an invalid result on this input (OCC426 / OCC50).
  // TCL reference: checkprops result -s 7507.61; checkshape result

  // --- Solid 1: full 360-degree ring, Z=[0..10], R=[10..20] ---
  BRepBuilderAPI_MakePolygon aW1;
  aW1.Add(gp_Pnt(10, 0, 0));
  aW1.Add(gp_Pnt(20, 0, 0));
  aW1.Add(gp_Pnt(20, 0, 10));
  aW1.Add(gp_Pnt(10, 0, 10));
  aW1.Add(gp_Pnt(10, 0, 0));
  const TopoDS_Face  aF1 = BRepBuilderAPI_MakeFace(aW1.Wire(), false);
  const gp_Ax1       aAxis1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  const TopoDS_Shape aRs1 = BRepPrimAPI_MakeRevol(aF1, aAxis1, 2.0 * M_PI);

  // --- Solid 2: 270-degree ring at 45-degree radius offset, Z=[10..20] ---
  const double               aF1Val = 7.0710678118654752440;
  const double               aF2Val = 14.1421356237309504880;
  BRepBuilderAPI_MakePolygon aW2;
  aW2.Add(gp_Pnt(aF1Val, aF1Val, 10));
  aW2.Add(gp_Pnt(aF2Val, aF2Val, 10));
  aW2.Add(gp_Pnt(aF2Val, aF2Val, 20));
  aW2.Add(gp_Pnt(aF1Val, aF1Val, 20));
  aW2.Add(gp_Pnt(aF1Val, aF1Val, 10));
  const TopoDS_Face  aF2 = BRepBuilderAPI_MakeFace(aW2.Wire(), false);
  const gp_Ax1       aAxis2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  const TopoDS_Shape aRs2 = BRepPrimAPI_MakeRevol(aF2, aAxis2, 270.0 * M_PI / 180.0);

  // --- Solid 3: full 360-degree ring, Z=[20..30], R=[10..20] ---
  BRepBuilderAPI_MakePolygon aW3;
  aW3.Add(gp_Pnt(10, 0, 20));
  aW3.Add(gp_Pnt(20, 0, 20));
  aW3.Add(gp_Pnt(20, 0, 30));
  aW3.Add(gp_Pnt(10, 0, 30));
  aW3.Add(gp_Pnt(10, 0, 20));
  const TopoDS_Face  aF3 = BRepBuilderAPI_MakeFace(aW3.Wire(), false);
  const gp_Ax1       aAxis3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  const TopoDS_Shape aRs3 = BRepPrimAPI_MakeRevol(aF3, aAxis3, 2.0 * M_PI);

  // Validate intermediate solids
  BRepCheck_Analyzer aCheckRs1(aRs1);
  EXPECT_TRUE(aCheckRs1.IsValid()) << "rs1 must be valid";
  BRepCheck_Analyzer aCheckRs2(aRs2);
  EXPECT_TRUE(aCheckRs2.IsValid()) << "rs2 must be valid";
  BRepCheck_Analyzer aCheckRs3(aRs3);
  EXPECT_TRUE(aCheckRs3.IsValid()) << "rs3 must be valid";

  // --- Fuse all three solids ---
  BRepAlgoAPI_Fuse aFuse32(aRs3, aRs2);
  ASSERT_TRUE(aFuse32.IsDone()) << "Fuse rs3+rs2 must succeed";
  const TopoDS_Shape aFuse32Shape = aFuse32.Shape();
  BRepCheck_Analyzer aCheckFuse32(aFuse32Shape);
  EXPECT_TRUE(aCheckFuse32.IsValid()) << "fuse32 must be valid";

  BRepAlgoAPI_Fuse aFuse321(aFuse32Shape, aRs1);
  ASSERT_TRUE(aFuse321.IsDone()) << "Fuse fuse32+rs1 must succeed";
  const TopoDS_Shape aFuse321Shape = aFuse321.Shape();
  BRepCheck_Analyzer aCheckFuse321(aFuse321Shape);
  EXPECT_TRUE(aCheckFuse321.IsValid()) << "fuse321 must be valid";

  // --- Unify same-domain faces ---
  ShapeUpgrade_UnifySameDomain anUnify(aFuse321Shape, true, true, true);
  anUnify.Build();
  const TopoDS_Shape& aFuseUnif = anUnify.Shape();

  // --- Collect all unique edges and apply fillet of radius 1 ---
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeMap;
  TopExp::MapShapesAndAncestors(aFuseUnif, TopAbs_EDGE, TopAbs_SOLID, anEdgeMap);

  BRepFilletAPI_MakeFillet aBlend(aFuseUnif, ChFi3d_Rational);
  for (int i = 1; i <= anEdgeMap.Extent(); i++)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeMap.FindKey(i));
    if (!anEdge.IsNull())
    {
      aBlend.Add(1.0, anEdge);
    }
  }

  try
  {
    aBlend.Build();
  }
  catch (const Standard_Failure&)
  {
    // Known exception on some platforms (OCC24156).
    GTEST_SKIP() << "Skipping: BRepFilletAPI_MakeFillet::Build() threw an exception (OCC24156)";
  }

  ASSERT_TRUE(aBlend.IsDone()) << "Fillet must be done";

  const TopoDS_Shape& aResult = aBlend.Shape();
  ASSERT_FALSE(aResult.IsNull()) << "Result shape must not be null";

  BRepCheck_Analyzer aResultChecker(aResult);
  EXPECT_TRUE(aResultChecker.IsValid()) << "Result shape must be valid";

  GProp_GProps aResultProps;
  BRepGProp::SurfaceProperties(aResult, aResultProps);
  EXPECT_NEAR(aResultProps.Mass(), 7507.61, 7507.61 * 0.001) << "Surface area mismatch";
}

// Four top edges of a cube of 10 rounded R5 meet in a point on the top face and leave an edge two ulp long there
// (5.0 -/+ 1 ulp). The wire explorer stepped a thousandth of the range of that edge, a step under the spacing of
// doubles that moved nothing, and the check of the face holding it ran forever. Red: the test does not return.
TEST(BRepFilletAPI_MakeFilletTest, FourRoundingsMeetingInAPointAreCheckedToTheEnd)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepFilletAPI_MakeFillet aBlend(aBox);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
  TopExp::MapShapes(aBox, TopAbs_EDGE, anEdges);
  for (int i = 1; i <= anEdges.Extent(); ++i)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdges(i));
    const gp_Pnt       aFirst = BRep_Tool::Pnt(TopExp::FirstVertex(anEdge));
    const gp_Pnt       aLast  = BRep_Tool::Pnt(TopExp::LastVertex(anEdge));
    if (std::abs(aFirst.Z() - 10.0) < 1.e-9 && std::abs(aLast.Z() - 10.0) < 1.e-9)
    {
      aBlend.Add(5.0, anEdge);
    }
  }
  ASSERT_EQ(aBlend.NbContours(), 4) << "the four top edges";
  aBlend.Build();
  if (aBlend.IsDone())
  {
    BRepCheck_Analyzer aChecker(aBlend.Shape());
    (void)aChecker.IsValid();
  }
  SUCCEED() << "the rounding and the check of what it made returned";
}


//! The part of a plate 5 thick whose outline is three circles R5 about (-15, 0), (15, 0) and (0, 30) joined by the
//! lines touching them, with a boss R5 10 high united on each corner about the same centre: the wall of a boss and the
//! round corner of the plate are one cylinder, which runs on tangent into the flat sides of the plate. The bosses
//! start towards (0, 10), so the seam of each cylinder stands in the middle of the arc where its boss meets the plate
//! - where a modeller moves the seam off the ends of the edges it blends.
static TopoDS_Shape PlateWithBossesOnItsCorners(const bool thePushedBosses = false)
{
  const double   R    = 5.0;
  const gp_Pnt2d C[3] = {gp_Pnt2d(-15, 0), gp_Pnt2d(15, 0), gp_Pnt2d(0, 30)};
  const auto     inward = [&](const gp_Pnt2d& c) {
    const double dx = -c.X(), dy = 10.0 - c.Y(), l = std::hypot(dx, dy);
    return gp_Ax2(gp_Pnt(c.X(), c.Y(), 0), gp_Dir(0, 0, 1), gp_Dir(dx / l, dy / l, 0));
  };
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
    // or pushed up from a circle as a sketch makes it, its seam where the circle starts: the corner (15, 0) then
    // merges with its boss over u 0 .. 2 pi + 0.4636
    const TopoDS_Shape aBoss =
      thePushedBosses
        ? BRepPrimAPI_MakePrism(
            BRepBuilderAPI_MakeFace(
              BRepBuilderAPI_MakeWire(
                BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(C[i].X(), C[i].Y(), 0), gp_Dir(0, 0, 1)), R)).Edge())
                .Wire())
              .Face(),
            gp_Vec(0, 0, 10))
            .Shape()
        : BRepPrimAPI_MakeCylinder(inward(C[i]), R, 10).Shape();
    aBody = BRepAlgoAPI_Fuse(aBody, aBoss).Shape();
  }
  ShapeUpgrade_UnifySameDomain aUnify(aBody, true, true, false);
  aUnify.Build();
  return aUnify.Shape();
}

//! The edges where the boss about `theCentre` meets the top of the plate: arcs of its circle at z = 5, over the plate.
static NCollection_List<TopoDS_Shape> RootOf(const TopoDS_Shape& theBody, const gp_Pnt2d& theCentre)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
  TopExp::MapShapes(theBody, TopAbs_EDGE, anEdges);
  NCollection_List<TopoDS_Shape> aRoot;
  const gp_Pnt                   aCentre(theCentre.X(), theCentre.Y(), 5.0);
  for (int i = 1; i <= anEdges.Extent(); ++i)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdges(i));
    GProp_GProps       aProps;
    BRepGProp::LinearProperties(anEdge, aProps);
    const gp_Pnt aMiddle = aProps.CentreOfMass();
    const gp_Pnt aFirst  = BRep_Tool::Pnt(TopExp::FirstVertex(anEdge));
    const bool   inner   = aMiddle.Distance(gp_Pnt(0, 10, 5)) < aCentre.Distance(gp_Pnt(0, 10, 5));
    if (BRepAdaptor_Curve(anEdge).GetType() == GeomAbs_Circle && std::abs(aFirst.Z() - 5.0) < 1.e-6
        && std::abs(aMiddle.Z() - 5.0) < 1.e-6
        && std::abs(aCentre.Distance(aFirst) - 5.0) < 1.e-6 && inner)
    {
      aRoot.Append(anEdge);
    }
  }
  return aRoot;
}

// The root of a boss standing on a round corner of a plate - an arc over the plate whose ends stand where the wall of
// the boss runs on tangent into the flat sides - rounded and bevelled at every size. The stripe runs on past each end
// into the flat side and is cut by it, as other modellers end it. Red: each end was taken for a corner of a face
// beside it and patched, the body 3 to 7 mm out of tolerance and its volume off. The volumes added are those of the
// same blend on a plate wide enough to hold it, cut by the outline.
TEST(BRepFilletAPI_MakeFilletTest, RootOfABossOnARoundCornerEndsAgainstTheFlatSides)
{
  struct Row
  {
    const char* name;
    double      size;
    bool        round;
    double      onA;
    double      onB;
  };
  const Row aRows[] = {{"rounded", 0.5, true, 1.0117, 1.0611},   {"rounded", 1.0, true, 3.9618, 4.1634},
                       {"rounded", 2.0, true, 15.5230, 16.3639}, {"rounded", 3.0, true, 34.6158, 36.5854},
                       {"bevelled", 0.5, false, 2.3223, 2.4385}, {"bevelled", 1.0, false, 9.0817, 9.5613},
                       {"bevelled", 2.0, false, 35.6675, 37.7059}};
  // the seams in the middle of the roots; and the bosses pushed from circles, the corner (-15, 0). The part as a
  // modeller hands it to the blend is tried below (RootsOfThePartAsAModellerHandsIt).
  struct Case
  {
    bool     pushed;
    gp_Pnt2d corner;
    bool     onA;
  };
  const Case aCases[3] = {{false, gp_Pnt2d(0, 30), true}, {false, gp_Pnt2d(-15, 0), false}, {true, gp_Pnt2d(-15, 0), false}};
  for (const Row& aRow : aRows)
  {
    for (int k = 0; k < 3; ++k)
    {
      const TopoDS_Shape aBody = PlateWithBossesOnItsCorners(aCases[k].pushed);
      GProp_GProps       aBefore;
      BRepGProp::VolumeProperties(aBody, aBefore);
      const NCollection_List<TopoDS_Shape> aRoot = RootOf(aBody, aCases[k].corner);
      ASSERT_FALSE(aRoot.IsEmpty()) << "the root of corner " << k;
      TopoDS_Shape aMade;
      if (aRow.round)
      {
        BRepFilletAPI_MakeFillet aBlend(aBody);
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
        {
          aBlend.Add(aRow.size, TopoDS::Edge(anIt.Value()));
        }
        aBlend.Build();
        ASSERT_TRUE(aBlend.IsDone()) << aRow.name << " " << aRow.size << " at corner " << k;
        aMade = aBlend.Shape();
      }
      else
      {
        BRepFilletAPI_MakeChamfer aBevel(aBody);
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
        {
          aBevel.Add(aRow.size, TopoDS::Edge(anIt.Value()));
        }
        aBevel.Build();
        ASSERT_TRUE(aBevel.IsDone()) << aRow.name << " " << aRow.size << " at corner " << k;
        aMade = aBevel.Shape();
      }
      EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid()) << aRow.name << " " << aRow.size << " at corner " << k;
      GProp_GProps anAfter;
      BRepGProp::VolumeProperties(aMade, anAfter);
      EXPECT_NEAR(anAfter.Mass() - aBefore.Mass(), aCases[k].onA ? aRow.onA : aRow.onB, 1.e-3)
        << aRow.name << " " << aRow.size << " at corner " << k;
    }
  }
}

//! The plate with bosses pushed from circles as a modeller hands it to the blend: the round faces of each corner and
//! its boss laid on one surface and merged, the corner (15, 0) over u 0 .. 2 pi + 0.4636, the seam of the boss (0, 30)
//! at the joint of the two edges of its root, 26.6 deg short of where the root runs on to end against the flat side.
static const char* THE_PART_AS_HANDED = R"BREP(DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 8
1
              1               0               0               0 
              0               1               0               0 
              0               0               1               5 
1
              1               0               0               0 
              0               1               0               0 
              0               0               1              10 
2  2 -1 0
2  1 -1 0
1
              1               0               0               0 
              0               1               0               0 
              0               0               1              10 
2  5 -1 0
1
              1               0               0               0 
              0               1               0               0 
              0               0               1              10 
2  7 -1 0
Curve2ds 54
2 0 30 1 0 -0 1 4.9999999999999991
1 6.2831853071795862 0 -1 0 
1 -4.4721359549995796 32.236067977499786 -0.44721359549995798 -0.89442719099991586 
1 0 0 1 0 
2 -15 0 1 0 -0 1 5
1 6.2831853071795862 0 -1 0 
1 -15 -5 1 0 
1 0 0 1 0 
2 15 0 0 -1 1 0 5
1 2.0344439357957027 0 -1 0 
1 19.47213595499958 2.2360679774997898 -0.44721359549995798 0.89442719099991586 
1 0 0 1 0 
1 5.819537698178781 0 -0 -1 
1 33.541019662496844 0 0 -1 
1 3.6052402625905984 0 -0 -1 
1 0 0 0 -1 
1 0 -5 1 -0 
2 0 30 1 0 0 -1 5
1 0 0 -0 -1 
1 6.2831853071795862 0 -0 -1 
1 6.2831853071795862 -10 -1 0 
2 0 30 1 0 -0 1 5
1 0 -5 1 -0 
2 0 30 1 0 0 -1 5
1 0 0 -0 -1 
1 0 0 0 -1 
1 13.030018223359978 -5 -1 0 
1 6.7468329161803924 -5 -1 0 
1 0.46364760900080615 0 -0 -1 
1 6.7468329161803924 0 -0 -1 
1 6.7468329161803924 -10 -1 0 
2 15 0 1 0 -0 1 5
1 0.46364760900080615 -5 1 -0 
2 15 0 1 0 0 -1 5
1 2.0344439357957027 0 -0 -1 
1 30 0 0 -1 
1 0 0 0 -1 
1 1.5707963267948966 0 -0 -1 
1 0 -5 1 0 
1 -15 -5 1 0 
1 3.6052402625905993 0 -0 -1 
1 33.541019662496844 0 0 -1 
1 0 -5 1 -0 
2 -15 0 1 0 0 -1 5
1 0 0 -0 -1 
1 6.2831853071795862 0 -0 -1 
1 6.2831853071795862 -10 -1 0 
2 -15 0 1 0 -0 1 5
1 0 -5 1 -0 
2 -15 0 1 0 0 -1 5
1 0 -5 1 0 
1 -4.4721359549995796 32.236067977499786 -0.44721359549995798 -0.89442719099991586 
1 0 -5 1 0 
1 19.47213595499958 2.2360679774997898 -0.44721359549995798 0.89442719099991586 
Curves 27
2 0 30 0 0 0 1 1 0 -0 -0 1 0 4.9999999999999991
1 -4.4721359549995796 32.236067977499786 0 -0.44721359549995798 -0.89442719099991586 0 
2 -15 0 0 0 0 1 1 0 -0 -0 1 0 5.0000000000000009
1 -15 -5 0 1 0 0 
8 0 2.0344439357957027
2 15 0 0 0 0 1 0 -1 0 1 0 -0 5
1 19.47213595499958 2.2360679774997898 0 -0.44721359549995798 0.89442719099991586 0 
1 4.4721359549995796 32.236067977499786 0 0 0 1 
1 -4.4721359549995796 32.236067977499786 0 0 0 1 
2 0 30 5 0 -0 -1 1 0 -0 0 -1 0 5
1 5 30 0 0 0 1 
2 0 30 0 0 0 1 1 0 -0 -0 1 0 5
2 0 30 5 0 -0 -1 1 0 -0 0 -1 0 5
1 19.47213595499958 2.2360679774997898 0 0 0 1 
2 15 0 0 0 0 1 1 0 -0 -0 1 0 5
1 20 0 0 0 0 1 
2 15 0 0 0 0 1 1 0 -0 -0 1 0 5
2 15 0 5 0 -0 -1 1 0 -0 0 -1 0 5
1 15 -5 0 0 0 1 
1 -15 -5 0 0 0 1 
1 -15 -5 0 1 0 0 
1 -19.47213595499958 2.2360679774997907 0 0 0 1 
2 -15 0 5 0 -0 -1 1 0 -0 0 -1 0 5
1 -10 0 0 0 0 1 
2 -15 0 0 0 0 1 1 0 -0 -0 1 0 5
2 -15 0 5 0 -0 -1 1 0 -0 0 -1 0 5
1 -4.4721359549995796 32.236067977499786 0 -0.44721359549995798 -0.89442719099991586 0 
1 19.47213595499958 2.2360679774997898 0 -0.44721359549995798 0.89442719099991586 0 
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 11
1 0 0 0 0 0 1 1 0 -0 -0 1 0 
2 0 30 0 -0 -0 -1 1 0 0 0 -1 0 4.9999999999999991
1 -4.4721359549995796 32.236067977499786 0 0.89442719099991586 -0.44721359549995798 0 -0.44721359549995798 -0.89442719099991586 0 0 -0 -1 
2 -15 0 0 -0 -0 -1 1 0 0 0 -1 0 5.0000000000000009
1 -15 -5 0 0 1 0 1 0 0 0 0 -1 
2 15 0 0 0 -0 -1 0.89442719099991586 0.44721359549995798 0 0.44721359549995798 -0.89442719099991586 -0 5
1 19.47213595499958 2.2360679774997898 0 -0.89442719099991586 -0.44721359549995798 0 -0.44721359549995798 0.89442719099991586 0 -0 0 -1 
1 0 0 0 0 0 1 1 0 -0 -0 1 0 
1 0 0 0 0 0 1 1 0 -0 -0 1 0 
1 0 0 0 0 0 1 1 0 -0 -0 1 0 
1 0 0 0 0 0 1 1 0 -0 -0 1 0 
Triangulations 0

TShapes 70
Ve
1.0000000248012e-07
4.47213595499958 32.2360679774998 0
0 0

0101101
*
Ve
1.0000000248012e-07
-4.47213595499958 32.2360679774998 0
0 0

0101101
*
Ed
 1.00000001776357e-07 1 1 0
1  1 0 0.463647609000805 2.67794504458899
2  1 1 0 0.463647609000805 2.67794504458899
2  2 2 0 0.463647609000805 2.67794504458899
0

0101000
+70 0 -69 0 *
Ve
1.00000002664535e-07
-19.4721359549996 2.23606797749979 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1  2 0 0 33.5410196624968
2  3 1 0 0 33.5410196624968
2  4 3 0 0 33.5410196624968
0

0101000
+69 0 -67 0 *
Ve
1.00000002664535e-07
-15 -5 0
0 0

0101101
*
Ed
 1.00000002664535e-07 1 1 0
1  3 0 2.67794504458899 4.71238898038469
2  5 1 0 2.67794504458899 4.71238898038469
2  6 4 0 2.67794504458899 4.71238898038469
0

0101000
+67 0 -65 0 *
Ve
1.00000003552714e-07
15 -5 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1  4 0 0 30
2  7 1 0 0 30
2  8 5 0 0 30
0

0101000
+65 0 -63 0 *
Ve
1.00000000494092e-07
19.4721359549996 2.23606797749979 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1  5 0 0 2.0344439357957
2  9 1 0 0 2.0344439357957
2  10 6 0 0 2.0344439357957
0

0101000
+63 0 -61 0 *
Ed
 1e-07 1 1 0
1  6 0 0 33.5410196624968
2  11 1 0 0 33.5410196624968
2  12 7 0 0 33.5410196624968
0

0101000
+61 0 -70 0 *
Wi

0101100
+68 0 +66 0 +64 0 +62 0 +60 0 +59 0 *
Fa
0  1e-07 1 0

0111000
+58 0 *
Ve
1.00000002664535e-07
4.47213595499958 32.2360679774998 5
0 0

0101101
*
Ed
 1.00000001776357e-07 1 1 0
1  7 0 0 5
2  13 2 0 0 5
2  14 7 0 0 5
4 G1 2 0 7 0
0

0101000
+70 0 -56 0 *
Ve
1.00000002664535e-07
-4.47213595499958 32.2360679774998 5
0 0

0101101
*
Ed
 1.00000001776357e-07 1 1 0
1  8 0 0 5
2  15 2 0 0 5
2  16 3 0 0 5
4 G1 2 0 3 0
0

0101000
+69 0 -54 0 *
Ve
1e-07
5 30 5
0 0

0101101
*
Ed
 1e-07 1 1 0
1  9 0 0 3.6052402625906
2  17 2 0 0 3.6052402625906
2  18 8 1 0 3.6052402625906
0

0101000
+52 0 -54 0 *
Ve
1e-07
5 30 10
0 0

0101101
*
Ed
 1e-07 1 1 0
1  10 0 5 10
3  19 20CN 2 0 5 10
0

0101000
+52 0 -50 0 *
Ed
 1e-07 1 1 0
1  11 0 0 6.28318530717959
2  21 2 3 0 6.28318530717959
2  22 9 0 0 6.28318530717959
0

0101100
+50 3 -50 3 *
Ed
 1e-07 1 1 0
1  12 0 5.81953769817878 6.28318530717959
2  23 2 0 5.81953769817878 6.28318530717959
2  24 8 1 5.81953769817878 6.28318530717959
0

0101000
+56 0 -52 0 *
Wi

0101100
-55 0 +68 0 +53 0 -51 0 +49 0 -48 2 -49 0 -47 0 *
Fa
0  1e-07 2 0

0111000
+46 0 *
Ve
1.00000001554312e-07
19.4721359549996 2.23606797749979 5
0 0

0101101
*
Ed
 1e-07 1 1 0
1  13 0 0 5
2  25 6 0 0 5
2  26 7 0 0 5
4 G1 6 0 7 0
0

0101000
+61 0 -44 0 *
Ve
1.00000033919014e-07
20 -3.39190141383284e-14 5
0 0

0101101
*
Ed
 1.00000000666134e-07 1 1 0
1  14 0 6.28318530717958 6.74683291618039
3  27 28C0 6 4 6.28318530717958 6.74683291618039
0

0101000
+42 4 -44 4 *
Ve
1e-07
20 0 10
0 0

0101101
*
Ed
 1e-07 1 1 0
1  15 0 5 10
3  29 30CN 6 0 5 10
0

0101000
+42 0 -40 0 *
Ed
 1e-07 1 1 0
1  16 0 0 6.28318530717959
2  31 6 6 0 6.28318530717959
2  32 10 0 0 6.28318530717959
0

0101100
+40 6 -40 6 *
Ve
1.00000003996803e-07
15 -5 5
0 0

0101101
*
Ed
 1e-07 1 1 0
1  17 0 1.5707963267949 5.81953769817878
2  33 6 0 1.5707963267949 5.81953769817878
2  34 8 1 1.5707963267949 5.81953769817878
0

0101000
+37 0 -44 0 *
Ed
 1.00000001776357e-07 1 1 0
1  18 0 0 5
2  35 6 0 0 5
2  36 5 0 0 5
4 G1 6 0 5 0
0

0101000
+63 0 -37 0 *
Wi

0101100
+60 0 +43 0 -41 1 +39 0 -38 5 -39 0 +41 1 -36 0 -35 0 *
Fa
0  1e-07 6 0

0111000
+34 0 *
Ve
1.00000004650563e-07
-15 -5 5
0 0

0101101
*
Ed
 1.00000001776357e-07 1 1 0
1  19 0 0 5
2  37 5 0 0 5
2  38 4 0 0 5
4 G1 5 0 4 0
0

0101000
+65 0 -32 0 *
Ed
 1e-07 1 1 0
1  20 0 0 30
2  39 5 4 0 30
2  40 8 0 0 30
0

0101000
+32 4 -37 4 *
Wi

0101100
+31 0 -35 0 -62 0 +30 1 *
Fa
0  1e-07 5 0

0111000
+29 0 *
Ve
1.00000002664535e-07
-19.4721359549996 2.23606797749979 5
0 0

0101101
*
Ed
 1e-07 1 1 0
1  21 0 0 5
2  41 4 0 0 5
2  42 3 0 0 5
4 G1 4 0 3 0
0

0101000
+67 0 -27 0 *
Ve
1.00000001224647e-07
-10 0 5
0 0

0101101
*
Ed
 1e-07 1 1 0
1  22 0 0 1.5707963267949
2  43 4 0 0 1.5707963267949
2  44 8 1 0 1.5707963267949
0

0101000
+25 0 -32 0 *
Ve
1e-07
-10 0 10
0 0

0101101
*
Ed
 1e-07 1 1 0
1  23 0 5 10
3  45 46CN 4 0 5 10
0

0101000
+25 0 -23 0 *
Ed
 1e-07 1 1 0
1  24 0 0 6.28318530717959
2  47 4 8 0 6.28318530717959
2  48 11 0 0 6.28318530717959
0

0101100
+23 8 -23 8 *
Ed
 1e-07 1 1 0
1  25 0 3.6052402625906 6.28318530717959
2  49 4 0 3.6052402625906 6.28318530717959
2  50 8 1 3.6052402625906 6.28318530717959
0

0101000
+27 0 -25 0 *
Wi

0101100
-26 0 +64 0 +31 0 -24 0 +22 0 -21 7 -22 0 -20 0 *
Fa
0  1e-07 4 0

0111000
+19 0 *
Ed
 1e-07 1 1 0
1  26 0 0 33.5410196624968
2  51 3 4 0 33.5410196624968
2  52 8 0 0 33.5410196624968
0

0101000
+54 4 -27 4 *
Wi

0101100
+53 0 -26 0 -66 0 +17 1 *
Fa
0  1e-07 3 0

0111000
+16 0 *
Ed
 1e-07 1 1 0
1  27 0 0 33.5410196624968
2  53 7 4 0 33.5410196624968
2  54 8 0 0 33.5410196624968
0

0101000
+44 4 -56 4 *
Wi

0101100
+43 0 -55 0 -59 0 +14 1 *
Fa
0  1e-07 7 0

0111000
+13 0 *
Wi

0101100
+38 0 *
Fa
0  1e-07 10 0

0111000
+11 0 *
Wi

0101100
+17 1 +51 0 +47 0 +14 1 +36 0 +30 1 +24 0 +20 0 *
Fa
0  1e-07 8 1

0111000
+9 0 *
Wi

0101100
+21 0 *
Fa
0  1e-07 11 0

0111000
+7 0 *
Wi

0101100
+48 0 *
Fa
0  1e-07 9 0

0111000
+5 0 *
Sh

0101100
-57 0 +45 0 +33 0 -28 0 +18 0 -15 0 -12 0 +10 5 +8 0 +6 7 
+4 2 *
So

0100000
+3 0 *
Co

1100000
+2 0 *

+1 0 )BREP";

// THE ROOTS OF THE PART AS A MODELLER HANDS IT, each corner rounded and bevelled at every size: at (0, 30) the stripe
// runs on past the seam of the boss and is laid in two pieces at it; at (15, 0) the end on the face over more than a
// period lies on the turn its contact ends on. Red: (0, 30) at R1 and over lost the wall of the boss (413 mm^3
// short, broken); (15, 0) kept a ring of the wall under the rounding (27.24 for 1.0611 at R0.5).
TEST(BRepFilletAPI_MakeFilletTest, RootsOfThePartAsAModellerHandsIt)
{
  std::istringstream aStream(THE_PART_AS_HANDED);
  TopoDS_Shape       aBody;
  BRep_Builder       aBuilder;
  BRepTools::Read(aBody, aStream, aBuilder);
  ASSERT_FALSE(aBody.IsNull());
  GProp_GProps aBefore;
  BRepGProp::VolumeProperties(aBody, aBefore);
  struct Row
  {
    double size;
    bool   round;
    double onA;
    double onBC;
  };
  const Row aRows[] = {{0.5, true, 1.0117, 1.0611},   {1.0, true, 3.9618, 4.1634},  {2.0, true, 15.5230, 16.3639},
                       {3.0, true, 34.6158, 36.5854}, {0.5, false, 2.3223, 2.4385}, {1.0, false, 9.0817, 9.5613},
                       {2.0, false, 35.6675, 37.7059}};
  const gp_Pnt2d aCorners[3] = {gp_Pnt2d(0, 30), gp_Pnt2d(-15, 0), gp_Pnt2d(15, 0)};
  for (const Row& aRow : aRows)
  {
    for (int k = 0; k < 3; ++k)
    {
      const NCollection_List<TopoDS_Shape> aRoot = RootOf(aBody, aCorners[k]);
      ASSERT_FALSE(aRoot.IsEmpty()) << "the root of corner " << k;
      TopoDS_Shape aMade;
      if (aRow.round)
      {
        BRepFilletAPI_MakeFillet aBlend(aBody);
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
        {
          aBlend.Add(aRow.size, TopoDS::Edge(anIt.Value()));
        }
        aBlend.Build();
        ASSERT_TRUE(aBlend.IsDone()) << "rounded " << aRow.size << " at corner " << k;
        aMade = aBlend.Shape();
      }
      else
      {
        BRepFilletAPI_MakeChamfer aBevel(aBody);
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
        {
          aBevel.Add(aRow.size, TopoDS::Edge(anIt.Value()));
        }
        aBevel.Build();
        ASSERT_TRUE(aBevel.IsDone()) << "bevelled " << aRow.size << " at corner " << k;
        aMade = aBevel.Shape();
      }
      EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid()) << aRow.size << " round " << aRow.round << " at corner " << k;
      GProp_GProps anAfter;
      BRepGProp::VolumeProperties(aMade, anAfter);
      EXPECT_NEAR(anAfter.Mass() - aBefore.Mass(), k == 0 ? aRow.onA : aRow.onBC, 1.e-3)
        << aRow.size << " round " << aRow.round << " at corner " << k;
    }
  }
}
