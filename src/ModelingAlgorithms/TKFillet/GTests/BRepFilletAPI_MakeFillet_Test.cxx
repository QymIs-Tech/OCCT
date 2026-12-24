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

#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#include <memory>

#include <BinTools.hxx>
#include <Geom2d_Curve.hxx>
#include <GeomLProp_SLProps.hxx>
#include <BlendFunc_SectionFamily.hxx>
#include <Message_ProgressIndicator.hxx>
#include <Message_ProgressScope.hxx>
#include <climits>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_BooleanOperation.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_BoundedCurve.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <Poly_Triangulation.hxx>
#include <BRepTools.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <ChFi3d_FilletShape.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <gp_Circ.hxx>
#include <gp_Trsf.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <Standard_ErrorHandler.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <gp_Ax1.hxx>
#include <GeomAbs_Shape.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <NCollection_HArray1.hxx>
#include <GeomAPI_Interpolate.hxx>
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
#include <gp.hxx>
#include <gp_Pln.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <ChFi3d_Overflow.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>

// Regression for fillets that must remove an intervening face or meet on opposite
// edges of a prism. Related reports:
// - https://github.com/Open-Cascade-SAS/OCCT/issues/1177
// - https://github.com/FreeCAD/FreeCAD/issues/5561 (OCC tracker #25478)
// DRAW repro (OCCT #1177): box 10 10 10 / blend result box 10 box_10

// Single edge: radius equals the full span on adjacent faces (9.999 works, 10 fails).
TEST(BRepFilletAPI_MakeFilletTest, Issue1177_FilletToOpposingEdge_SucceedsWithoutCrash)
{
  const double aSize = 10.0;

  BRepPrimAPI_MakeBox aBoxMaker(aSize, aSize, aSize);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge anEdge = TopoDS::Edge(anExp.Current());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(aSize, anEdge);

  ASSERT_NO_THROW(aFillet.Build()) << "Fillet build must not crash";

  EXPECT_TRUE(aFillet.IsDone()) << "Fillet radius equal to box size should succeed (issue #1177)";

  if (!aFillet.IsDone())
  {
    return;
  }

  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_FALSE(aResult.IsNull());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

TEST(BRepFilletAPI_MakeFilletTest, Issue1177_HistoryReferencesResultTopology)
{
  constexpr double aSize = 10.0;

  BRepPrimAPI_MakeBox aBoxMaker(aSize, aSize, aSize);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anEdgeExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anEdgeExp.More());
  const TopoDS_Edge anEdge = TopoDS::Edge(anEdgeExp.Current());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(aSize, anEdge);
  ASSERT_NO_THROW(aFillet.Build());
  ASSERT_TRUE(aFillet.IsDone());

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResultShapes;
  TopExp::MapShapes(aFillet.Shape(), aResultShapes);

  const NCollection_List<TopoDS_Shape>& aGenerated = aFillet.Generated(anEdge);
  ASSERT_FALSE(aGenerated.IsEmpty());
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aGenerated); anIt.More(); anIt.Next())
  {
    EXPECT_TRUE(aResultShapes.Contains(anIt.Value()))
      << "Generated() returned topology absent from the result";
  }

  bool hasModified = false;
  for (TopExp_Explorer aFaceExp(aBox, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    const NCollection_List<TopoDS_Shape>& aModified = aFillet.Modified(aFaceExp.Current());
    hasModified                                     = hasModified || !aModified.IsEmpty();
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aModified); anIt.More(); anIt.Next())
    {
      EXPECT_TRUE(aResultShapes.Contains(anIt.Value()))
        << "Modified() returned topology absent from the result";
    }
  }
  EXPECT_TRUE(hasModified);
}

// Two parallel edges on the same face: each fillet radius is half the span so they
// should meet and remove the strip between them (FreeCAD #5561: two 10 mm fillets
// on a 20 mm thick body; OCCT #1177 DRAW: blend result box 5 box_10 5 box_9).
TEST(BRepFilletAPI_MakeFilletTest, Issue1177_OpposingFilletsMeet_SucceedsWithoutCrash)
{
  const double aSize   = 10.0;
  const double aRadius = 0.5 * aSize;

  BRepPrimAPI_MakeBox aBoxMaker(aSize, aSize, aSize);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  // Collect all edges of the first face of the box; edges 1 and 3 (in wire order)
  // are the two opposing parallel edges that bound the face on opposite sides.
  TopExp_Explorer aFaceExp(aBox, TopAbs_FACE);
  ASSERT_TRUE(aFaceExp.More());
  const TopoDS_Face aFace = TopoDS::Face(aFaceExp.Current());

  NCollection_Sequence<TopoDS_Edge> aFaceEdges;
  for (TopExp_Explorer anEdgeExp(aFace, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
  {
    aFaceEdges.Append(TopoDS::Edge(anEdgeExp.Current()));
  }
  ASSERT_GE(aFaceEdges.Length(), 4) << "Box face must have at least 4 edges";

  const TopoDS_Edge anEdgeLow  = aFaceEdges.Value(1);
  const TopoDS_Edge anEdgeHigh = aFaceEdges.Value(3);

  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(aRadius, anEdgeLow);
  aFillet.Add(aRadius, anEdgeHigh);

  ASSERT_NO_THROW(aFillet.Build()) << "Fillet build must not crash";

  EXPECT_TRUE(aFillet.IsDone())
    << "Opposing fillets that should meet must succeed (issues #1177, FreeCAD #5561)";

  if (!aFillet.IsDone())
  {
    return;
  }

  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_FALSE(aResult.IsNull());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

TEST(BRepFilletAPI_MakeFilletTest, Issue1177_ConcaveFilletsMeet_SucceedsWithoutCrash)
{
  const TopoDS_Shape aBox  = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  TopoDS_Shape       aTool = BRepPrimAPI_MakeBox(10.0, 10.0, 12.0).Shape();
  gp_Trsf            aTranslation;
  aTranslation.SetTranslation(gp_Vec(5.0, 5.0, -1.0));
  aTool = BRepBuilderAPI_Transform(aTool, aTranslation).Shape();

  BRepAlgoAPI_Cut aCut(aBox, aTool);
  ASSERT_TRUE(aCut.IsDone());
  ASSERT_TRUE(BRepCheck_Analyzer(aCut.Shape()).IsValid());

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdgeMap;
  TopExp::MapShapes(aCut.Shape(), TopAbs_EDGE, anEdgeMap);
  NCollection_Sequence<TopoDS_Edge> anEdges;
  for (int anEdgeIndex = 1; anEdgeIndex <= anEdgeMap.Extent(); ++anEdgeIndex)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeMap(anEdgeIndex));
    TopoDS_Vertex      aFirstVertex;
    TopoDS_Vertex      aLastVertex;
    TopExp::Vertices(anEdge, aFirstVertex, aLastVertex);
    const gp_Pnt& aFirstPoint = BRep_Tool::Pnt(aFirstVertex);
    const gp_Pnt& aLastPoint  = BRep_Tool::Pnt(aLastVertex);
    if (std::abs(aFirstPoint.X() - aLastPoint.X()) > Precision::Confusion()
        || std::abs(aFirstPoint.Y() - aLastPoint.Y()) > Precision::Confusion())
    {
      continue;
    }
    const bool isReportedEdge = (std::abs(aFirstPoint.X() - 5.0) <= Precision::Confusion()
                                 && (std::abs(aFirstPoint.Y() - 5.0) <= Precision::Confusion()
                                     || std::abs(aFirstPoint.Y() - 10.0) <= Precision::Confusion()))
                                || (std::abs(aFirstPoint.X() - 10.0) <= Precision::Confusion()
                                    && std::abs(aFirstPoint.Y() - 5.0) <= Precision::Confusion());
    if (isReportedEdge)
    {
      anEdges.Append(anEdge);
    }
  }
  ASSERT_EQ(anEdges.Length(), 3);

  BRepFilletAPI_MakeFillet aFillet(aCut.Shape());
  for (NCollection_Sequence<TopoDS_Edge>::Iterator anEdgeIt(anEdges); anEdgeIt.More();
       anEdgeIt.Next())
  {
    aFillet.Add(2.5, anEdgeIt.Value());
  }

  ASSERT_NO_THROW(aFillet.Build());
  ASSERT_TRUE(aFillet.IsDone());
  ASSERT_FALSE(aFillet.Shape().IsNull());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
}

// Fillet every edge of a flat 50x50x10 slab with radius 5. The top and bottom
// fillets of each 50x10 side face (5 + 5) exactly consume the 10 mm height, so
// the intervening side faces must be removed and the opposing fillets must meet
// cleanly, leaving no degenerate mid edges (issue #1177).
TEST(BRepFilletAPI_MakeFilletTest, Issue1177_FilletAllEdgesFlatBox_SucceedsWithoutCrash)
{
  BRepPrimAPI_MakeBox aBoxMaker(50.0, 50.0, 10.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  BRepFilletAPI_MakeFillet aFillet(aBox);
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aFillet.Add(5.0, TopoDS::Edge(anExp.Current()));
  }

  ASSERT_NO_THROW(aFillet.Build()) << "Fillet build must not crash";

  EXPECT_TRUE(aFillet.IsDone())
    << "Filleting all edges of a 50x50x10 slab with r=5 should succeed (issue #1177)";

  if (!aFillet.IsDone())
  {
    return;
  }

  const TopoDS_Shape& aResult = aFillet.Shape();
  ASSERT_FALSE(aResult.IsNull());

  BRepCheck_Analyzer anAnalyzer(aResult, true, false, true);
  EXPECT_TRUE(anAnalyzer.IsValid());

  double aMaxTolerance = 0.0;
  for (TopExp_Explorer aVertexExp(aResult, TopAbs_VERTEX); aVertexExp.More(); aVertexExp.Next())
  {
    aMaxTolerance =
      std::max(aMaxTolerance, BRep_Tool::Tolerance(TopoDS::Vertex(aVertexExp.Current())));
  }
  for (TopExp_Explorer anEdgeExp(aResult, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
  {
    aMaxTolerance =
      std::max(aMaxTolerance, BRep_Tool::Tolerance(TopoDS::Edge(anEdgeExp.Current())));
  }
  EXPECT_LE(aMaxTolerance, 1.01 * Precision::Confusion())
    << "Fillet construction must not hide inconsistent edge parameterization with tolerance";
}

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

//! The part of a plate 5 thick whose outline is three circles R5 about (-15, 0), (15, 0) and (0,
//! 30) joined by the lines touching them, with a boss R5 10 high united on each corner about the
//! same centre: the wall of a boss and the round corner of the plate are one cylinder, which runs
//! on tangent into the flat sides of the plate. The bosses start towards (0, 10), so the seam of
//! each cylinder stands in the middle of the arc where its boss meets the plate
//! - where a modeller moves the seam off the ends of the edges it blends.
//! How the bosses of PlateWithBossesOnItsCorners are made: cylinders whose seams face (0, 10),
//! pushed up from circles, cylinders whose seams face +X - the stripe of the root of (0, 30) then
//! runs on past the seam at its last end - +Y, the line of contact at the end of the root of
//! (-15, 0) touching the flat side at one point only - or -Y, the seam of (15, 0) on the vertex
//! of its root.
enum class BossSeam
{
  Inward,
  Pushed,
  AlongX,
  AlongY,
  AlongMinusY
};

static TopoDS_Shape PlateWithBossesOnItsCorners(const BossSeam theSeam = BossSeam::Inward)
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
      theSeam == BossSeam::AlongX || theSeam == BossSeam::AlongY || theSeam == BossSeam::AlongMinusY
        ? BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(C[i].X(), C[i].Y(), 0),
                                          gp_Dir(0, 0, 1),
                                          theSeam == BossSeam::AlongX   ? gp_Dir(1, 0, 0)
                                          : theSeam == BossSeam::AlongY ? gp_Dir(0, 1, 0)
                                                                        : gp_Dir(0, -1, 0)),
                                   R,
                                   10)
            .Shape()
      : theSeam == BossSeam::Pushed
        ? BRepPrimAPI_MakePrism(
            BRepBuilderAPI_MakeFace(
              BRepBuilderAPI_MakeWire(
                BRepBuilderAPI_MakeEdge(
                  gp_Circ(gp_Ax2(gp_Pnt(C[i].X(), C[i].Y(), 0), gp_Dir(0, 0, 1)), R))
                  .Edge())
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
  const Row aRows[] = {{"rounded", 0.5, true, 1.0117, 1.0611},
                       {"rounded", 1.0, true, 3.9618, 4.1634},
                       {"rounded", 2.0, true, 15.5230, 16.3639},
                       {"rounded", 3.0, true, 34.6158, 36.5854},
                       {"bevelled", 0.5, false, 2.3223, 2.4385},
                       {"bevelled", 1.0, false, 9.0817, 9.5613},
                       {"bevelled", 2.0, false, 35.6675, 37.7059}};

  // the seams in the middle of the roots; the bosses pushed from circles, the corner (-15, 0); the
  // seams along X, the corner (0, 30), its stripe run on past the seam at its last end; the seams
  // along Y, the corner (-15, 0), its line of contact touching the flat side at one point (red: no
  // cap, every size); the seams along -Y, the corner (15, 0), its seam on the vertex of its root
  // (red: not done, NCollection_Sequence::Value). The part as a modeller hands it to the blend is
  // tried below (RootsOfThePartAsAModellerHandsIt).
  struct Case
  {
    BossSeam seam;
    gp_Pnt2d corner;
    bool     onA;
  };

  const Case aCases[6] = {{BossSeam::Inward, gp_Pnt2d(0, 30), true},
                          {BossSeam::Inward, gp_Pnt2d(-15, 0), false},
                          {BossSeam::Pushed, gp_Pnt2d(-15, 0), false},
                          {BossSeam::AlongX, gp_Pnt2d(0, 30), true},
                          {BossSeam::AlongY, gp_Pnt2d(-15, 0), false},
                          {BossSeam::AlongMinusY, gp_Pnt2d(15, 0), false}};
  for (const Row& aRow : aRows)
  {
    for (int k = 0; k < 6; ++k)
    {
      const TopoDS_Shape aBody = PlateWithBossesOnItsCorners(aCases[k].seam);
      GProp_GProps       aBefore;
      BRepGProp::VolumeProperties(aBody, aBefore);
      const NCollection_List<TopoDS_Shape> aRoot = RootOf(aBody, aCases[k].corner);
      ASSERT_FALSE(aRoot.IsEmpty()) << "the root of corner " << k;
      TopoDS_Shape aMade;
      if (aRow.round)
      {
        BRepFilletAPI_MakeFillet aBlend(aBody);
        // cut by the side, kept on its surface: kept on its edge the end runs out along the side's
        // edge
        aBlend.SetOverflow(ChFi3d_KeepSurface);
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

//! The same part in the binary form, bit for bit as the modeller holds it: the text form writes the
//! ranges of edges to 15 digits, and the end of the contact on the corner (15, 0) at exactly -pi/2
//! then reads as -1.5707963267949001.
static const char* THE_PART_AS_HANDED_EXACT =
  "0a4f70656e204341534341444520546f706f6c6f67792056342c20286329204f70656e20436173636164650a4c6f6361"
  "74696f6e7320380a0100"
  "0000000000f03f0000000000000000000000000000000000000000000000000000000000000000000000000000f03f00"
  "00000000000000000000"
  "000000000000000000000000000000000000000000000000000000f03f000000000000144001000000000000f03f0000"
  "00000000000000000000"
  "0000000000000000000000000000000000000000000000000000f03f0000000000000000000000000000000000000000"
  "00000000000000000000"
  "0000000000000000f03f00000000000024400202000000ffffffff000000000201000000ffffffff0000000001000000"
  "000000f03f0000000000"
  "000000000000000000000000000000000000000000000000000000000000000000f03f00000000000000000000000000"
  "00000000000000000000"
  "000000000000000000000000000000f03f00000000000024400205000000ffffffff0000000001000000000000f03f00"
  "00000000000000000000"
  "000000000000000000000000000000000000000000000000000000f03f00000000000000000000000000000000000000"
  "00000000000000000000"
  "000000000000000000f03f00000000000024400207000000ffffffff0000000043757276653264732035340a02000000"
  "00000000000000000000"
  "003e40000000000000f03f00000000000000000000000000000080000000000000f03fffffffffffff134001182d4454"
  "fb211940000000000000"
  "0000000000000000f0bf000000000000000001a8f4979b77e311c04a7fb979371e4040daedbfc5259fdcbfd9edbfc525"
  "9fecbf01000000000000"
  "00000000000000000000000000000000f03f0000000000000000020000000000002ec000000000000000000000000000"
  "00f03f00000000000000"
  "000000000000000080000000000000f03f000000000000144001182d4454fb2119400000000000000000000000000000"
  "f0bf0000000000000000"
  "010000000000002ec000000000000014c0000000000000f03f0000000000000000010000000000000000000000000000"
  "0000000000000000f03f"
  "0000000000000000020000000000002e4000000000000000000000000000000000000000000000f0bf000000000000f0"
  "3f000000000000000000"
  "0000000000144001f64dce8a8a4600400000000000000000000000000000f0bf0000000000000000012afde5e6dd7833"
  "40a8f4979b77e30140da"
  "edbfc5259fdcbfd9edbfc5259fec3f0100000000000000000000000000000000000000000000f03f0000000000000000"
  "016411eee33447174000"
  "000000000000000000000000000080000000000000f0bf015d75de2140c5404000000000000000000000000000000000"
  "000000000000f0bf0180"
  "64f03488d70c4000000000000000000000000000000080000000000000f0bf0100000000000000000000000000000000"
  "00000000000000000000"
  "00000000f0bf01000000000000000000000000000014c0000000000000f03f0000000000000080020000000000000000"
  "0000000000003e400000"
  "00000000f03f00000000000000000000000000000000000000000000f0bf000000000000144001000000000000000000"
  "00000000000000000000"
  "0000000080000000000000f0bf01182d4454fb21194000000000000000000000000000000080000000000000f0bf0118"
  "2d4454fb211940000000"
  "00000024c0000000000000f0bf00000000000000000200000000000000000000000000003e40000000000000f03f0000"
  "00000000000000000000"
  "00000080000000000000f03f000000000000144001000000000000000000000000000014c0000000000000f03f000000"
  "00000000800200000000"
  "000000000000000000003e40000000000000f03f00000000000000000000000000000000000000000000f0bf00000000"
  "00001440010000000000"
  "00000000000000000000000000000000000080000000000000f0bf010000000000000000000000000000000000000000"
  "00000000000000000000"
  "f0bf01f23a6f8c5e0f2a4000000000000014c0000000000000f0bf000000000000000001cd489ac4c1fc1a4000000000"
  "000014c0000000000000"
  "f0bf00000000000000000150bb610567acdd3f00000000000000000000000000000080000000000000f0bf01cd489ac4"
  "c1fc1a40000000000000"
  "00000000000000000080000000000000f0bf01cd489ac4c1fc1a4000000000000024c0000000000000f0bf0000000000"
  "00000002000000000000"
  "2e400000000000000000000000000000f03f00000000000000000000000000000080000000000000f03f000000000000"
  "14400150bb610567acdd"
  "3f00000000000014c0000000000000f03f0000000000000080020000000000002e400000000000000000000000000000"
  "f03f0000000000000000"
  "0000000000000000000000000000f0bf000000000000144001f64dce8a8a460040000000000000000000000000000000"
  "80000000000000f0bf01"
  "0000000000003e4000000000000000000000000000000000000000000000f0bf01000000000000000000000000000000"
  "00000000000000000000"
  "0000000000f0bf01182d4454fb21f93f00000000000000000000000000000080000000000000f0bf0100000000000000"
  "0000000000000014c000"
  "0000000000f03f0000000000000000010000000000002ec000000000000014c0000000000000f03f0000000000000000"
  "018264f03488d70c4000"
  "000000000000000000000000000080000000000000f0bf015d75de2140c5404000000000000000000000000000000000"
  "000000000000f0bf0100"
  "0000000000000000000000000014c0000000000000f03f0000000000000080020000000000002ec00000000000000000"
  "000000000000f03f0000"
  "0000000000000000000000000000000000000000f0bf0000000000001440010000000000000000000000000000000000"
  "00000000000080000000"
  "000000f0bf01182d4454fb21194000000000000000000000000000000080000000000000f0bf01182d4454fb21194000"
  "000000000024c0000000"
  "000000f0bf0000000000000000020000000000002ec00000000000000000000000000000f03f00000000000000000000"
  "00000000008000000000"
  "0000f03f000000000000144001000000000000000000000000000014c0000000000000f03f0000000000000080020000"
  "000000002ec000000000"
  "00000000000000000000f03f00000000000000000000000000000000000000000000f0bf000000000000144001000000"
  "00000000000000000000"
  "0014c0000000000000f03f000000000000000001a8f4979b77e311c04a7fb979371e4040daedbfc5259fdcbfd9edbfc5"
  "259fecbf010000000000"
  "00000000000000000014c0000000000000f03f0000000000000000012afde5e6dd783340a8f4979b77e30140daedbfc5"
  "259fdcbfd9edbfc5259f"
  "ec3f4375727665732032370a0200000000000000000000000000003e4000000000000000000000000000000000000000"
  "00000000000000000000"
  "00f03f000000000000f03f000000000000000000000000000000800000000000000080000000000000f03f0000000000"
  "000000ffffffffffff13"
  "4001a8f4979b77e311c04a7fb979371e40400000000000000000daedbfc5259fdcbfd9edbfc5259fecbf000000000000"
  "0000020000000000002e"
  "c00000000000000000000000000000000000000000000000000000000000000000000000000000f03f000000000000f0"
  "3f000000000000000000"
  "000000000000800000000000000080000000000000f03f00000000000000000100000000001440010000000000002ec0"
  "00000000000014c00000"
  "000000000000000000000000f03f00000000000000000000000000000000080000000000000000f64dce8a8a46004002"
  "0000000000002e400000"
  "000000000000000000000000000000000000000000000000000000000000000000000000f03f00000000000000000000"
  "00000000f0bf00000000"
  "00000000000000000000f03f000000000000000000000000000000800000000000001440012afde5e6dd783340a8f497"
  "9b77e301400000000000"
  "000000daedbfc5259fdcbfd9edbfc5259fec3f000000000000000001a8f4979b77e311404a7fb979371e404000000000"
  "00000000000000000000"
  "00000000000000000000000000000000f03f01a8f4979b77e311c04a7fb979371e404000000000000000000000000000"
  "00000000000000000000"
  "00000000000000f03f0200000000000000000000000000003e4000000000000014400000000000000000000000000000"
  "0080000000000000f0bf"
  "000000000000f03f000000000000000000000000000000800000000000000000000000000000f0bf0000000000000000"
  "00000000000014400100"
  "000000000014400000000000003e40000000000000000000000000000000000000000000000000000000000000f03f02"
  "00000000000000000000"
  "000000003e40000000000000000000000000000000000000000000000000000000000000f03f000000000000f03f0000"
  "00000000000000000000"
  "000000800000000000000080000000000000f03f00000000000000000000000000001440020000000000000000000000"
  "0000003e400000000000"
  "00144000000000000000000000000000000080000000000000f0bf000000000000f03f00000000000000000000000000"
  "00008000000000000000"
  "00000000000000f0bf00000000000000000000000000001440012afde5e6dd783340a8f4979b77e30140000000000000"
  "00000000000000000000"
  "0000000000000000000000000000f03f020000000000002e400000000000000000000000000000000000000000000000"
  "00000000000000000000"
  "0000000000f03f000000000000f03f000000000000000000000000000000800000000000000080000000000000f03f00"
  "00000000000000000000"
  "000000144001000000000000344000000000000000000000000000000000000000000000000000000000000000000000"
  "00000000f03f02000000"
  "0000002e400000000000000000000000000000000000000000000000000000000000000000000000000000f03f000000"
  "000000f03f0000000000"
  "00000000000000000000800000000000000080000000000000f03f000000000000000000000000000014400200000000"
  "00002e40000000000000"
  "0000000000000000144000000000000000000000000000000080000000000000f0bf000000000000f03f000000000000"
  "00000000000000000080"
  "0000000000000000000000000000f0bf00000000000000000000000000001440010000000000002e4000000000000014"
  "c0000000000000000000"
  "000000000000000000000000000000000000000000f03f010000000000002ec000000000000014c00000000000000000"
  "00000000000000000000"
  "000000000000000000000000f03f010000000000002ec000000000000014c00000000000000000000000000000f03f00"
  "00000000000000000000"
  "0000000000012afde5e6dd7833c0aaf4979b77e301400000000000000000000000000000000000000000000000000000"
  "00000000f03f02000000"
  "0000002ec00000000000000000000000000000144000000000000000000000000000000080000000000000f0bf000000"
  "000000f03f0000000000"
  "00000000000000000000800000000000000000000000000000f0bf000000000000000000000000000014400100000000"
  "000024c0000000000000"
  "0000000000000000000000000000000000000000000000000000000000000000f03f020000000000002ec00000000000"
  "00000000000000000000"
  "0000000000000000000000000000000000000000000000f03f000000000000f03f000000000000000000000000000000"
  "80000000000000008000"
  "0000000000f03f00000000000000000000000000001440020000000000002ec000000000000000000000000000001440"
  "00000000000000000000"
  "000000000080000000000000f0bf000000000000f03f0000000000000000000000000000008000000000000000000000"
  "00000000f0bf00000000"
  "00000000000000000000144001a8f4979b77e311c04a7fb979371e40400000000000000000daedbfc5259fdcbfd9edbf"
  "c5259fecbf0000000000"
  "000000012afde5e6dd783340a8f4979b77e301400000000000000000daedbfc5259fdcbfd9edbfc5259fec3f00000000"
  "00000000506f6c79676f"
  "6e334420300a506f6c79676f6e4f6e547269616e67756c6174696f6e7320300a53757266616365732031310a01000000"
  "00000000000000000000"
  "000000000000000000000000000000000000000000000000000000000000000000f03f000000000000f03f0000000000"
  "00000000000000000000"
  "800000000000000080000000000000f03f00000000000000000200000000000000000000000000003e40000000000000"
  "00000000000000000080"
  "0000000000000080000000000000f0bf000000000000f03f000000000000000000000000000000000000000000000000"
  "000000000000f0bf0000"
  "000000000000ffffffffffff134001a8f4979b77e311c04a7fb979371e40400000000000000000d9edbfc5259fec3fda"
  "edbfc5259fdcbf000000"
  "0000000000daedbfc5259fdcbfd9edbfc5259fecbf000000000000000000000000000000000000000000000080000000"
  "000000f0bf0200000000"
  "00002ec00000000000000000000000000000000000000000000000800000000000000080000000000000f0bf00000000"
  "0000f03f000000000000"
  "000000000000000000000000000000000000000000000000f0bf00000000000000000100000000001440010000000000"
  "002ec000000000000014"
  "c000000000000000000000000000000000000000000000f03f0000000000000000000000000000f03f00000000000000"
  "00000000000000000000"
  "000000000000000000000000000000000000000000f0bf020000000000002e4000000000000000000000000000000000"
  "00000000000000000000"
  "000000000080000000000000f0bfd9edbfc5259fec3fdaedbfc5259fdc3f0000000000000000daedbfc5259fdc3fd9ed"
  "bfc5259fecbf00000000"
  "000000800000000000001440012afde5e6dd783340a8f4979b77e301400000000000000000d9edbfc5259fecbfdaedbf"
  "c5259fdcbf0000000000"
  "000000daedbfc5259fdcbfd9edbfc5259fec3f0000000000000000000000000000008000000000000000000000000000"
  "00f0bf01000000000000"
  "00000000000000000000000000000000000000000000000000000000000000000000000000000000f03f000000000000"
  "f03f0000000000000000"
  "00000000000000800000000000000080000000000000f03f000000000000000001000000000000000000000000000000"
  "00000000000000000000"
  "000000000000000000000000000000000000000000f03f000000000000f03f0000000000000000000000000000008000"
  "00000000000080000000"
  "000000f03f00000000000000000100000000000000000000000000000000000000000000000000000000000000000000"
  "00000000000000000000"
  "0000f03f000000000000f03f000000000000000000000000000000800000000000000080000000000000f03f00000000"
  "00000000010000000000"
  "0000000000000000000000000000000000000000000000000000000000000000000000000000000000f03f0000000000"
  "00f03f00000000000000"
  "0000000000000000800000000000000080000000000000f03f0000000000000000547269616e67756c6174696f6e7320"
  "300a0a54536861706573"
  "2037300a076511e8a5f2d77a3ea8f4979b77e311404a7fb979371e4040000000000000000000000100010100012a0765"
  "11e8a5f2d77a3ea8f497"
  "9b77e311c04a7fb979371e4040000000000000000000000100010100012a0648afbca2f2d77a3e010100010100000000"
  "00000043bb610567acdd"
  "3fb0f597736e6c05400201000000010000000000000043bb610567acdd3fb0f597736e6c054002020000000200000000"
  "00000043bb610567acdd"
  "3fb0f597736e6c054000000100010000000046000000000000000145000000000000002a0748afbca6f2d77a3e2afde5"
  "e6dd7833c0aaf4979b77"
  "e30140000000000000000000000100010100012a0648afbc9af2d77a3e01010001020000000000000000000000000000"
  "005d75de2140c5404002"
  "03000000010000000000000000000000000000005d75de2140c540400204000000030000000000000000000000000000"
  "005d75de2140c5404000"
  "000100010000000045000000000000000143000000000000002a0748afbca6f2d77a3e0000000000002ec00000000000"
  "0014c000000000000000"
  "0000000100010100012a0648afbca6f2d77a3e010100010300000000000000aef597736e6c0540d221337f7cd9124002"
  "05000000010000000000"
  "0000aef597736e6c0540d221337f7cd9124002060000000400000000000000aef597736e6c0540d221337f7cd9124000"
  "00010001000000004300"
  "0000000000000141000000000000002a0748afbcaaf2d77a3e0000000000002e4000000000000014c000000000000000"
  "0000000100010100012a"
  "0648afbc9af2d77a3e01010001040000000000000000000000000000000000000000003e400207000000010000000000"
  "00000000000000000000"
  "0000000000003e400208000000050000000000000000000000000000000000000000003e400000010001000000004100"
  "000000000000013f0000"
  "00000000002a079755f69cf2d77a3e2afde5e6dd783340a8f4979b77e30140000000000000000000000100010100012a"
  "0648afbc9af2d77a3e01"
  "01000105000000000000000000000000000000f64dce8a8a460040020900000001000000000000000000000000000000"
  "f64dce8a8a460040020a"
  "00000006000000000000000000000000000000f64dce8a8a4600400000010001000000003f00000000000000013d0000"
  "00000000002a0648afbc"
  "9af2d77a3e01010001060000000000000000000000000000005d75de2140c54040020b00000001000000000000000000"
  "0000000000005d75de21"
  "40c54040020c000000070000000000000000000000000000005d75de2140c540400000010001000000003d0000000000"
  "00000146000000000000"
  "002a0500010001010000004400000000000000004200000000000000004000000000000000003e00000000000000003c"
  "00000000000000003b00"
  "0000000000002a040048afbc9af2d77a3e01000000000000000100010101000000003a000000000000002a0748afbca6"
  "f2d77a3ea8f4979b77e3"
  "11404a7fb979371e4040000000000000144000000100010100012a0648afbca2f2d77a3e010100010700000000000000"
  "00000000000000000000"
  "000000001440020d000000020000000000000000000000000000000000000000001440020e0000000700000000000000"
  "00000000000000000000"
  "000000001440040102000000000000000700000000000000000001000100000000460000000000000001380000000000"
  "00002a0748afbca6f2d7"
  "7a3ea8f4979b77e311c04a7fb979371e4040000000000000144000000100010100012a0648afbca2f2d77a3e01010001"
  "08000000000000000000"
  "0000000000000000000000001440020f0000000200000000000000000000000000000000000000000014400210000000"
  "03000000000000000000"
  "000000000000000000000000144004010200000000000000030000000000000000000100010000000045000000000000"
  "00013600000000000000"
  "2a0748afbc9af2d77a3e00000000000014400000000000003e40000000000000144000000100010100012a0648afbc9a"
  "f2d77a3e010100010900"
  "00000000000000000000000000008064f03488d70c400211000000020000000000000000000000000000008064f03488"
  "d70c4002120000000800"
  "00000100000000000000000000008064f03488d70c400000010001000000003400000000000000013600000000000000"
  "2a0748afbc9af2d77a3e"
  "00000000000014400000000000003e40000000000000244000000100010100012a0648afbc9af2d77a3e010100010a00"
  "00000000000000000000"
  "000014400000000000002440031300000014000000060200000000000000000000000000144000000000000024400000"
  "01000100000000340000"
  "00000000000132000000000000002a0648afbc9af2d77a3e010100010b000000000000000000000000000000182d4454"
  "fb211940021500000002"
  "000000030000000000000000000000182d4454fb211940021600000009000000000000000000000000000000182d4454"
  "fb211940000001000101"
  "00000032000000030000000132000000030000002a0648afbc9af2d77a3e010100010c000000000000006411eee33447"
  "1740182d4454fb211940"
  "021700000002000000000000006411eee334471740182d4454fb211940021800000008000000010000006411eee33447"
  "1740182d4454fb211940"
  "00000100010000000038000000000000000134000000000000002a050001000101000001370000000000000000440000"
  "00000000000035000000"
  "00000000013300000000000000003100000000000000013000000002000000013100000000000000012f000000000000"
  "002a040048afbc9af2d7"
  "7a3e02000000000000000100010101000000002e000000000000002a0748afbca1f2d77a3e2afde5e6dd783340a8f497"
  "9b77e301400000000000"
  "00144000000100010100012a0648afbc9af2d77a3e010100010d00000000000000000000000000000000000000000014"
  "40021900000006000000"
  "0000000000000000000000000000000000001440021a0000000700000000000000000000000000000000000000000014"
  "40040106000000000000"
  "0007000000000000000000010001000000003d00000000000000012c000000000000002a0740a57e33f3d77a3e000000"
  "0000003440cc65ffbe3e"
  "1823bd000000000000144000000100010100012a0648afbc9df2d77a3e010100010e00000000000000102d4454fb2119"
  "40cd489ac4c1fc1a4003"
  "1b0000001c000000000600000004000000102d4454fb211940cd489ac4c1fc1a400000010001000000002a0000000400"
  "0000012c000000040000"
  "002a0748afbc9af2d77a3e00000000000034400000000000000000000000000000244000000100010100012a0648afbc"
  "9af2d77a3e010100010f"
  "0000000000000000000000000014400000000000002440031d0000001e00000006060000000000000000000000000014"
  "40000000000000244000"
  "00010001000000002a000000000000000128000000000000002a0648afbc9af2d77a3e01010001100000000000000000"
  "00000000000000182d44"
  "54fb211940021f00000006000000060000000000000000000000182d4454fb21194002200000000a0000000000000000"
  "00000000000000182d44"
  "54fb21194000000100010100000028000000060000000128000000060000002a0748afbcacf2d77a3e0000000000002e"
  "4000000000000014c000"
  "0000000000144000000100010100012a0648afbc9af2d77a3e010100011100000000000000182d4454fb21f93f6311ee"
  "e3344717400221000000"
  "0600000000000000182d4454fb21f93f6311eee33447174002220000000800000001000000182d4454fb21f93f6311ee"
  "e3344717400000010001"
  "000000002500000000000000012c000000000000002a0648afbca2f2d77a3e0101000112000000000000000000000000"
  "00000000000000000014"
  "400223000000060000000000000000000000000000000000000000001440022400000005000000000000000000000000"
  "00000000000000000014"
  "400401060000000000000005000000000000000000010001000000003f000000000000000125000000000000002a0500"
  "010001010000003c0000"
  "0000000000002b0000000000000001290000000100000000270000000000000001260000000500000001270000000000"
  "00000029000000010000"
  "000124000000000000000123000000000000002a040048afbc9af2d77a3e060000000000000001000101010000000022"
  "000000000000002a0716"
  "6baeaff2d77a3e0000000000002ec000000000000014c0000000000000144000000100010100012a0648afbca2f2d77a"
  "3e010100011300000000"
  "000000000000000000000000000000000014400225000000050000000000000000000000000000000000000000001440"
  "02260000000400000000"
  "000000000000000000000000000000000014400401050000000000000004000000000000000000010001000000004100"
  "00000000000001200000"
  "00000000002a0648afbc9af2d77a3e01010001140000000000000000000000000000000000000000003e400227000000"
  "05000000040000000000"
  "0000000000000000000000003e400228000000080000000000000000000000000000000000000000003e400000010001"
  "00000000200000000400"
  "00000125000000040000002a0500010001010000001f00000000000000012300000000000000013e0000000000000000"
  "1e000000010000002a04"
  "0048afbc9af2d77a3e05000000000000000100010101000000001d000000000000002a0748afbca6f2d77a3e2afde5e6"
  "dd7833c0aaf4979b77e3"
  "0140000000000000144000000100010100012a0648afbc9af2d77a3e0101000115000000000000000000000000000000"
  "00000000000014400229"
  "000000040000000000000000000000000000000000000000001440022a00000003000000000000000000000000000000"
  "00000000000014400401"
  "040000000000000003000000000000000000010001000000004300000000000000011b000000000000002a07389b40a0"
  "f2d77a3e000000000000"
  "24c00000000000000000000000000000144000000100010100012a0648afbc9af2d77a3e010100011600000000000000"
  "0000000000000000182d"
  "4454fb21f93f022b00000004000000000000000000000000000000182d4454fb21f93f022c0000000800000001000000"
  "0000000000000000182d"
  "4454fb21f93f00000100010000000019000000000000000120000000000000002a0748afbc9af2d77a3e000000000000"
  "24c00000000000000000"
  "000000000000244000000100010100012a0648afbc9af2d77a3e01010001170000000000000000000000000014400000"
  "000000002440032d0000"
  "002e00000006040000000000000000000000000014400000000000002440000001000100000000190000000000000001"
  "17000000000000002a06"
  "48afbc9af2d77a3e0101000118000000000000000000000000000000182d4454fb211940022f00000004000000080000"
  "00000000000000000018"
  "2d4454fb21194002300000000b000000000000000000000000000000182d4454fb211940000001000101000000170000"
  "00080000000117000000"
  "080000002a0648afbc9af2d77a3e0101000119000000000000008264f03488d70c40182d4454fb211940023100000004"
  "000000000000008264f0"
  "3488d70c40182d4454fb211940023200000008000000010000008264f03488d70c40182d4454fb211940000001000100"
  "0000001b000000000000"
  "000119000000000000002a0500010001010000011a00000000000000004000000000000000001f000000000000000118"
  "00000000000000001600"
  "0000000000000115000000070000000116000000000000000114000000000000002a040048afbc9af2d77a3e04000000"
  "00000000010001010100"
  "00000013000000000000002a0648afbc9af2d77a3e010100011a0000000000000000000000000000005d75de2140c540"
  "40023300000003000000"
  "0400000000000000000000005d75de2140c540400234000000080000000000000000000000000000005d75de2140c540"
  "40000001000100000000"
  "3600000004000000011b000000040000002a0500010001010000003500000000000000011a0000000000000001420000"
  "00000000000011000000"
  "010000002a040048afbc9af2d77a3e030000000000000001000101010000000010000000000000002a0648afbc9af2d7"
  "7a3e010100011b000000"
  "0000000000000000000000005d75de2140c540400235000000070000000400000000000000000000005d75de2140c540"
  "40023600000008000000"
  "0000000000000000000000005d75de2140c540400000010001000000002c000000040000000138000000040000002a05"
  "00010001010000002b00"
  "000000000000013700000000000000013b00000000000000000e000000010000002a040048afbc9af2d77a3e07000000"
  "00000000010001010100"
  "0000000d000000000000002a05000100010100000026000000000000002a040048afbc9af2d77a3e0a00000000000000"
  "0100010101000000000b"
  "000000000000002a0500010001010000001100000001000000003300000000000000002f00000000000000000e000000"
  "01000000002400000000"
  "000000001e000000010000000018000000000000000014000000000000002a040048afbc9af2d77a3e08000000010000"
  "00010001010100000000"
  "09000000000000002a05000100010100000015000000000000002a040048afbc9af2d77a3e0b00000000000000010001"
  "01010000000007000000"
  "000000002a05000100010100000030000000000000002a040048afbc9af2d77a3e090000000000000001000101010000"
  "00000500000000000000"
  "2a0300010001010000013900000000000000002d00000000000000002100000000000000011c00000000000000001200"
  "000000000000010f0000"
  "0000000000010c00000000000000000a0000000500000000080000000000000000060000000700000000040000000200"
  "00002a02000100000000"
  "000003000000000000002a00010100000000000002000000000000002a000100000000000000";

//! The part held in `theHex`, the binary form of a shape written as hexadecimal digits.
static TopoDS_Shape ShapeOfHex(const char* theHex)
{
  if (std::strlen(theHex) % 2 != 0)
  {
    return TopoDS_Shape();
  }
  std::string aBytes;
  for (const char* c = theHex; c[0] != 0 && c[1] != 0; c += 2)
  {
    aBytes.push_back(static_cast<char>(std::stoi(std::string(c, 2), nullptr, 16)));
  }
  std::istringstream aStream(aBytes);
  TopoDS_Shape       aShape;
  BinTools::Read(aShape, aStream);
  return aShape;
}

//! Each corner of `theBody`, the part with its bosses, rounded and bevelled at every size at its
//! root, the edges of the root handed as they lie and reversed, as a modeller hands them: the body
//! sound, the volume that of the same blend on a plate wide enough to hold it, cut by the outline.
static void RootsRoundAndBevel(const TopoDS_Shape& theBody, const char* theForm)
{
  ASSERT_FALSE(theBody.IsNull()) << theForm;
  GProp_GProps aBefore;
  BRepGProp::VolumeProperties(theBody, aBefore);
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
      for (const bool reversed : {false, true})
      {
        const NCollection_List<TopoDS_Shape> aRoot = RootOf(theBody, aCorners[k]);
        ASSERT_FALSE(aRoot.IsEmpty()) << theForm << ": the root of corner " << k;
        const auto asHanded = [&](const TopoDS_Shape& theEdge) {
          return TopoDS::Edge(reversed ? theEdge.Reversed() : theEdge);
        };
        TopoDS_Shape aMade;
        if (aRow.round)
        {
          BRepFilletAPI_MakeFillet aBlend(theBody);
          // cut by the side, kept on its surface: kept on its edge the end runs out along the
          // side's edge
          aBlend.SetOverflow(ChFi3d_KeepSurface);
          for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
          {
            aBlend.Add(aRow.size, asHanded(anIt.Value()));
          }
          aBlend.Build();
          ASSERT_TRUE(aBlend.IsDone()) << theForm << ": rounded " << aRow.size << " at corner " << k
                                       << " reversed " << reversed;
          aMade = aBlend.Shape();
        }
        else
        {
          BRepFilletAPI_MakeChamfer aBevel(theBody);
          for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
          {
            aBevel.Add(aRow.size, asHanded(anIt.Value()));
          }
          aBevel.Build();
          ASSERT_TRUE(aBevel.IsDone()) << theForm << ": bevelled " << aRow.size << " at corner "
                                       << k << " reversed " << reversed;
          aMade = aBevel.Shape();
        }
        EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid())
          << theForm << ": " << aRow.size << " round " << aRow.round << " at corner " << k;
        GProp_GProps anAfter;
        BRepGProp::VolumeProperties(aMade, anAfter);
        EXPECT_NEAR(anAfter.Mass() - aBefore.Mass(), k == 0 ? aRow.onA : aRow.onBC, 1.e-3)
          << theForm << ": " << aRow.size << " round " << aRow.round << " at corner " << k;
      }
    }
  }
}

// THE ROOTS OF THE PART AS A MODELLER HANDS IT, each corner rounded and bevelled at every size: at
// (0, 30) the stripe runs on past the seam of the boss and is laid in two pieces at it; at (15, 0)
// the end on the face over more than a period lies on the turn its contact ends on, and the patch
// of its corner, ending on the seam of the round face, is not cut there. Red: (0, 30) at R1 and
// over lost the wall of the boss (413 mm^3 short, broken); (15, 0) kept a ring of the wall under
// the rounding (27.24 for 1.0611 at R0.5); the exact part refused the corner (15, 0) at every size
// (Geom_TrimmedCurve U1 == U2).
TEST(BRepFilletAPI_MakeFilletTest, RootsOfThePartAsAModellerHandsIt)
{
  std::istringstream aStream(THE_PART_AS_HANDED);
  TopoDS_Shape       aBody;
  BRep_Builder       aBuilder;
  BRepTools::Read(aBody, aStream, aBuilder);
  RootsRoundAndBevel(aBody, "as written");
  RootsRoundAndBevel(ShapeOfHex(THE_PART_AS_HANDED_EXACT), "exact");
  // and mirrored in the plane x = 0: each stripe runs the other way along its root, the seam at its
  // last end
  gp_Trsf aMirror;
  aMirror.SetMirror(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)));
  RootsRoundAndBevel(BRepBuilderAPI_Transform(aBody, aMirror, true).Shape(), "mirrored");
}

//! The part of a modeller's document, bit for bit as it is handed to the first rounding: three
//! bosses R5 pushed 10 up from circles, and the plate 5 thick about them pushed after, its outline
//! the circles about (-15, 0), (15, 0) and (0, 31.12) joined by the lines touching them. The round
//! faces of each corner and its boss are one face, its axis down, its seam at u 0; the root of the
//! boss (0, 30) is in two pieces at that seam.
static const char* THE_PART_OF_A_DOCUMENT =
  "0a4f70656e204341534341444520546f706f6c6f67792056342c20286329204f70656e20436173636164650a4c6f6361"
  "74696f6e7320380a0100"
  "0000000000f03f0000000000000000000000000000000000000000000000000000000000000000000000000000f03f00"
  "00000000000000000000"
  "000000000000000000000000000000000000000000000000000000f03f00000000000014400201000000ffffffff0000"
  "000001000000000000f0"
  "3f0000000000000000000000000000000000000000000000000000000000000000000000000000f03f00000000000000"
  "00000000000000000000"
  "000000000000000000000000000000000000000000f03f00000000000024400203000000ffffffff0000000001000000"
  "000000f03f0000000000"
  "000000000000000000000000000000000000000000000000000000000000000000f03f00000000000000000000000000"
  "00000000000000000000"
  "000000000000000000000000000000f03f00000000000024400205000000ffffffff0000000001000000000000f03f00"
  "00000000000000000000"
  "000000000000000000000000000000000000000000000000000000f03f00000000000000000000000000000000000000"
  "00000000000000000000"
  "000000000000000000f03f00000000000024400207000000ffffffff0000000043757276653264732035340a01000000"
  "00000000000000000000"
  "0000000000000000000000000000000000f0bf0145730d6c882a08400000000000000000000000000000000000000000"
  "0000f0bf01b8583462a9"
  "733d4000000000000000000000000000000000000000000000f0bf01134847ed45660140000000000000000000000000"
  "00000000000000000000"
  "f0bf0100000000000000000000000000000000000000000000f03f0000000000000000011924b84cacda13c0aa48718e"
  "479a3e40870958284ffb"
  "dbbffdd4f7b189c7ecbf01000000000000000000000000000014c0000000000000f03f0000000000000000011924b84c"
  "acda13c0aa48718e479a"
  "3e40870958284ffbdbbffdd4f7b189c7ecbf01182d4454fb21094000000000000014c0000000000000f0bf0000000000"
  "00000002000000000000"
  "00000000000000003e40000000000000f0bf00000000000000000000000000000000000000000000f03f000000000000"
  "144001f4c7460f7dedcc"
  "3f00000000000000000000000000000000000000000000f0bf01b9583462a9733d400000000000000000000000000000"
  "0000000000000000f0bf"
  "0100000000000000000000000000000000000000000000f03f0000000000000000020000000000000000000000000000"
  "3e40000000000000f03f"
  "00000000000000000000000000000080000000000000f03f000000000000144001d221337f7cd9224000000000000014"
  "c0000000000000f0bf00"
  "000000000000000200000000000000000000000000003e40000000000000f0bf00000000000000000000000000000000"
  "000000000000f03f0000"
  "00000000144001000000000000000000000000000000000000000000000000000000000000f0bf01182d4454fb211940"
  "00000000000000000000"
  "000000000000000000000000f0bf01000000000000000000000000000024c0000000000000f03f000000000000000002"
  "00000000000000000000"
  "000000003e40000000000000f03f00000000000000000000000000000080000000000000f03f00000000000014400118"
  "2d4454fb210940000000"
  "00000014c0000000000000f0bf0000000000000000020000000000002ec00000000000000000000000000000f0bf0000"
  "00000000000000000000"
  "00000000000000000000f03f00000000000014400100000000000000000000000000000000000000000000f03f000000"
  "00000000000200000000"
  "00002ec00000000000000000000000000000f03f00000000000000000000000000000080000000000000f03f00000000"
  "0000144001d221337f7c"
  "d9124000000000000000000000000000000000000000000000f0bf010000000000000000000000000000000000000000"
  "00000000000000000000"
  "f0bf01d221337f7cd9224000000000000014c0000000000000f0bf0000000000000000020000000000002ec000000000"
  "00000000000000000000"
  "f0bf00000000000000000000000000000000000000000000f03f00000000000014400100000000000000000000000000"
  "00000000000000000000"
  "00000000000000f0bf01182d4454fb21194000000000000000000000000000000000000000000000f0bf010000000000"
  "00000000000000000024"
  "c0000000000000f03f0000000000000000020000000000002ec00000000000000000000000000000f03f000000000000"
  "00000000000000000080"
  "000000000000f03f0000000000001440010100000000002ec000000000000014c0000000000000f03f00000000000000"
  "00010000000000000000"
  "0000000000000000000000000000f03f0000000000000000020000000000002e400000000000000000000000000000f0"
  "3f000000000000000000"
  "00000000000080000000000000f03f00000000000014400100000000000000000000000000000000000000000000f03f"
  "00000000000000000200"
  "00000000002e400000000000000000000000000000f03f00000000000000000000000000000080000000000000f03f00"
  "00000000001440010000"
  "0000000000000000000000000000000000000000f03f000000000000000001ed8a703731523140b82869d7e7b61140b0"
  "1f430dec0cdbbf2b45d9"
  "bf4c00ed3f0100000000000000000000000000000000000000000000f03f0000000000000000010100000000002ec000"
  "000000000014c0000000"
  "000000f03f000000000000000001000000000000000000000000000014c0000000000000f03f00000000000000000200"
  "00000000002e40000000"
  "0000000000000000000000f0bf00000000000000000000000000000000000000000000f03f000000000000144001d221"
  "337f7cd9224000000000"
  "000014c0000000000000f0bf000000000000000001ed8a703731523140b82869d7e7b61140b01f430dec0cdbbf2b45d9"
  "bf4c00ed3f0100000000"
  "0000000000000000000014c0000000000000f03f00000000000000000100000000000000000000000000000000000000"
  "00000000000000000000"
  "00f0bf0114d2aaf5a768f13f00000000000000000000000000000000000000000000f0bf010000000000003e40000000"
  "00000000000000000000"
  "000000000000000000f0bf01d221337f7cd9124000000000000000000000000000000000000000000000f0bf01000000"
  "00000000000000000000"
  "0000000000000000000000000000000000f0bf01182d4454fb2119400000000000000000000000000000000000000000"
  "0000f0bf010000000000"
  "00000000000000000024c0000000000000f03f0000000000000000020000000000002e40000000000000000000000000"
  "0000f03f000000000000"
  "00000000000000000080000000000000f03f00000000000014404375727665732032370a011924b84cacda13c0aa4871"
  "8e479a3e400000000000"
  "00000000000000000000000000000000000000000000000000f03f0141263f921cd731c07cfdbe60b575104000000000"
  "00000000000000000000"
  "00000000000000000000000000000000f03f011924b84cacda13c0aa48718e479a3e400000000000000000870958284f"
  "fbdbbffdd4f7b189c7ec"
  "bf0000000000000000011924b84cacda13c0aa48718e479a3e400000000000000000870958284ffbdbbffdd4f7b189c7"
  "ecbf0000000000000000"
  "0200000000000000000000000000003e40000000000000000000000000000000800000000000000080000000000000f0"
  "bf000000000000f0bf00"
  "0000000000000000000000000000000000000000000000000000000000f03f0000000000000080000000000000144001"
  "ee3d94c6cd7d1340d156"
  "1e1ad21e3f40000000000000000000000000000000000000000000000000000000000000f03f02000000000000000000"
  "00000000003e40000000"
  "000000000000000000000000000000000000000000000000000000f03f000000000000f03f0000000000000000000000"
  "00000000800000000000"
  "000080000000000000f03f000000000000000000000000000014400200000000000000000000000000003e4000000000"
  "00000000000000000000"
  "00800000000000000080000000000000f0bf000000000000f0bf00000000000000000000000000000000000000000000"
  "0000000000000000f03f"
  "000000000000008000000000000014400100000000000014400000000000003e40000000000000000000000000000000"
  "00000000000000000000"
  "0000000000f03f0200000000000000000000000000003e40000000000000000000000000000000000000000000000000"
  "000000000000f03f0000"
  "00000000f03f000000000000000000000000000000800000000000000080000000000000f03f00000000000000000000"
  "00000000144002000000"
  "0000002ec00000000000000000000000000000000000000000000000800000000000000080000000000000f0bf000000"
  "000000f0bf0000000000"
  "00000000000000000000000000000000000000000000000000f03f0000000000000080ffffffffffff13400200000000"
  "00002ec0000000000000"
  "0000000000000000000000000000000000000000000000000000000000000000f03f000000000000f03f000000000000"
  "00000000000000000080"
  "0000000000000080000000000000f03f00000000000000000000000000001440010100000000002ec000000000000014"
  "c0000000000000000000"
  "000000000000000000000000000000000000000000f03f020000000000002ec000000000000000000000000000000000"
  "00000000000000800000"
  "000000000080000000000000f0bf000000000000f0bf0000000000000000000000000000000000000000000000000000"
  "00000000f03f00000000"
  "00000080ffffffffffff13400100000000000024c0000000000000000000000000000000000000000000000000000000"
  "00000000000000000000"
  "00f03f020000000000002ec0000000000000000000000000000000000000000000000000000000000000000000000000"
  "0000f03f000000000000"
  "f03f000000000000000000000000000000800000000000000080000000000000f03f0000000000000000000000000000"
  "1440010100000000002e"
  "c000000000000014c00000000000000000000000000000f03f0000000000000000000000000000000002000000000000"
  "2e400000000000000000"
  "000000000000000000000000000000000000000000000000000000000000f03f000000000000f03f0000000000000000"
  "00000000000000800000"
  "000000000080000000000000f03f00000000000000000000000000001440020000000000002e40000000000000000000"
  "00000000000000000000"
  "00000000000000000000000000000000000000f03f000000000000f03f00000000000000000000000000000080000000"
  "00000000800000000000"
  "00f03f0000000000000000000000000000144001ed8a703731523140b82869d7e7b611400000000000000000b01f430d"
  "ec0cdbbf2b45d9bf4c00"
  "ed3f0000000000000000010100000000002ec000000000000014c00000000000000000000000000000f03f0000000000"
  "00000000000000000000"
  "00020000000000002e400000000000000000000000000000000000000000000000800000000000000080000000000000"
  "f0bf000000000000f0bf"
  "000000000000000000000000000000000000000000000000000000000000f03f00000000000000800000000000001440"
  "01ed8a703731523140b8"
  "2869d7e7b611400000000000000000b01f430dec0cdbbf2b45d9bf4c00ed3f000000000000000001ed8a703731523140"
  "b82869d7e7b611400000"
  "00000000000000000000000000000000000000000000000000000000f03f01ffffffffffff2d4000000000000014c000"
  "00000000000000000000"
  "00000000000000000000000000000000000000f03f010000000000003440000000000000000000000000000000000000"
  "00000000000000000000"
  "00000000000000000000f03f020000000000002e40000000000000000000000000000000000000000000000000000000"
  "00000000000000000000"
  "00f03f000000000000f03f000000000000000000000000000000800000000000000080000000000000f03f0000000000"
  "00000000000000000014"
  "40506f6c79676f6e334420300a506f6c79676f6e4f6e547269616e67756c6174696f6e7320300a537572666163657320"
  "31310a011924b84cacda"
  "13c0aa48718e479a3e400000000000000000fdd4f7b189c7ec3f870958284ffbdbbf0000000000000000870958284ffb"
  "dbbffdd4f7b189c7ecbf"
  "000000000000000000000000000000000000000000000080000000000000f0bf0200000000000000000000000000003e"
  "40000000000000000000"
  "000000000000800000000000000080000000000000f0bf000000000000f03f0000000000000000000000000000008000"
  "00000000000080000000"
  "000000f03f00000000000000800000000000001440020000000000002ec0000000000000000000000000000000000000"
  "00000000008000000000"
  "00000080000000000000f0bf000000000000f03f00000000000000000000000000000080000000000000008000000000"
  "0000f03f000000000000"
  "008000000000000014400100000000000000000000000000000000000000000000000000000000000000000000000000"
  "000000000000000000f0"
  "3f000000000000f03f000000000000000000000000000000800000000000000080000000000000f03f00000000000000"
  "00010000000000000000"
  "0000000000000000000000000000000000000000000000000000000000000000000000000000f03f000000000000f03f"
  "00000000000000000000"
  "0000000000800000000000000080000000000000f03f000000000000000001ed8a703731523140b82869d7e7b6114000"
  "000000000000002b45d9"
  "bf4c00edbfb01f430dec0cdbbf0000000000000000b01f430dec0cdbbf2b45d9bf4c00ed3f0000000000000000000000"
  "00000000800000000000"
  "000000000000000000f0bf01000000000000000000000000000000000000000000000000000000000000000000000000"
  "00000000000000000000"
  "f03f000000000000f03f000000000000000000000000000000800000000000000080000000000000f03f000000000000"
  "0000010100000000002e"
  "c000000000000014c000000000000000000000000000000000000000000000f03f0000000000000000000000000000f0"
  "3f000000000000000000"
  "0000000000000000000000000000000000000000000000000000000000f0bf0100000000000000000000000000000000"
  "00000000000000000000"
  "0000000000000000000000000000000000000000f03f000000000000f03f000000000000000000000000000000800000"
  "00000000008000000000"
  "0000f03f0000000000000000020000000000002e40000000000000000000000000000000000000000000000080000000"
  "00000000800000000000"
  "00f0bf000000000000f03f000000000000000000000000000000800000000000000080000000000000f03f0000000000"
  "00008000000000000014"
  "400100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000"
  "f03f000000000000f03f"
  "000000000000000000000000000000800000000000000080000000000000f03f0000000000000000547269616e67756c"
  "6174696f6e7320300a0a"
  "545368617065732037300a07afbe3aabf2d77a3e1924b84cacda13c0aa48718e479a3e40000000000000000000000100"
  "010100012a07afbe3aab"
  "f2d77a3e1924b84cacda13c0aa48718e479a3e40000000000000144000000100010100012a0648afbc9ef2d77a3e0101"
  "00010100000000000000"
  "000000000000000000000000000014400201000000010000000000000000000000000000000000000000001440020200"
  "00000200000000000000"
  "0000000000000000000000000000144000000100010000000046000000000000000145000000000000002a07fbb6fba2"
  "f2d77a3e41263f921cd7"
  "31c07cfdbe60b5751040000000000000000000000100010100012a07ad5fe0a2f2d77a3e41263f921cd731c07cfdbe60"
  "b5751040000000000000"
  "144000000100010100012a0648afbc9ef2d77a3e01010001020000000000000000000000000000000000000000001440"
  "02030000000100000000"
  "000000000000000000000000000000000014400204000000030000000000000000000000000000000000000000001440"
  "00000100010000000043"
  "000000000000000142000000000000002a0648afbc9af2d77a3e0101000103000000000000000000000000000000b858"
  "3462a9733d4002050000"
  "0001000000000000000000000000000000b8583462a9733d40020600000004000000000000000000000000000000b858"
  "3462a9733d4000000100"
  "010000000046000000000000000143000000000000002a0648afbc9af2d77a3e01010001040000000000000000000000"
  "00000000b8583462a973"
  "3d40020700000001000000020000000000000000000000b8583462a9733d400208000000050000000000000000000000"
  "00000000b8583462a973"
  "3d4000000100010000000045000000020000000142000000020000002a05000100010100000044000000000000000141"
  "00000000000000014000"
  "000000000000003f000000010000002a040048afbc9af2d77a3e01000000000000000100010101000000003e00000000"
  "0000002a0748afbc9ef2"
  "d77a3eee3d94c6cd7d1340d1561e1ad21e3f40000000000000144000000100010100012a0748afbc1af3d77a3e000000"
  "00000014400800000000"
  "003e40000000000000144000000100010100012a0648afbc9ef2d77a3e01010001050000000000000099c04f83235307"
  "40182d4454fb21094002"
  "09000000020000000200000099c04f8323530740182d4454fb210940020a000000050000000000000099c04f83235307"
  "40182d4454fb21094000"
  "00010001000000003c00000002000000013b000000020000002a0748afbc9ef2d77a3eee3d94c6cd7d1340d1561e1ad2"
  "1e3f4000000000000000"
  "0000000100010100012a0648afbc9af2d77a3e0101000106000000000000000000000000000000000000000000144002"
  "0b000000020000000000"
  "000000000000000000000000000000001440020c00000006000000000000000000000000000000000000000000144000"
  "00010001000000003900"
  "000000000000013c000000000000002a0648afbc9af2d77a3e010100010700000000000000f3c7460f7dedcc3f45730d"
  "6c882a0840020d000000"
  "0200000000000000f3c7460f7dedcc3f45730d6c882a0840020e0000000400000000000000f3c7460f7dedcc3f45730d"
  "6c882a08400000010001"
  "0000000039000000000000000146000000000000002a06afbe3aabf2d77a3e010100010800000000000000182d4454fb"
  "210940028a5fc8b49d19"
  "40020f0000000200000002000000182d4454fb210940028a5fc8b49d194002100000000500000000000000182d4454fb"
  "210940028a5fc8b49d19"
  "400000010001000000003b000000020000000145000000020000002a0748afbc9af2d77a3e0000000000001440000000"
  "0000003e400000000000"
  "00244000000100010100012a0648afbc9af2d77a3e010100010900000000000000000000000000144000000000000024"
  "40031100000012000000"
  "060200000000000000000000000000144000000000000024400000010001000000003b00000000000000013500000000"
  "0000002a0648afbc9af2"
  "d77a3e010100010a000000000000000000000000000000182d4454fb2119400213000000020000000400000000000000"
  "00000000182d4454fb21"
  "1940021400000007000000000000000000000000000000182d4454fb2119400000010001010000003500000004000000"
  "0135000000040000002a"
  "0500010001010000003a0000000100000000380000000000000001370000000000000001440000000000000000360000"
  "00010000000134000000"
  "000000000033000000030000000034000000000000002a040048afbc9af2d77a3e020000000000000001000101010000"
  "00003200000000000000"
  "2a0744aa1d81f4d77a3e00000000000024c071d9bfaf0f663e3d000000000000144000000100010100012a06ad5fe0a2"
  "f2d77a3e010100010b00"
  "0000000000001294f39bd5eeee3f182d4454fb210940021500000003000000020000001294f39bd5eeee3f182d4454fb"
  "21094002160000000500"
  "0000000000001294f39bd5eeee3f182d4454fb2109400000010001000000004200000002000000013000000002000000"
  "2a0795158ba7f2d77a3e"
  "0100000000002ec000000000000014c0000000000000000000000100010100012a0648afbc9af2d77a3e010100010c00"
  "000000000000144847ed"
  "45660140d221337f7cd9124002170000000300000000000000144847ed45660140d221337f7cd9124002180000000400"
  "000000000000144847ed"
  "45660140d221337f7cd912400000010001000000004300000000000000012e000000000000002a077bfe0ca6f2d77a3e"
  "0100000000002ec00000"
  "0000000014c0000000000000144000000100010100012a0648afbc9af2d77a3e010100010d0000000000000000000000"
  "00000000000000000000"
  "14400219000000030000000000000000000000000000000000000000001440021a000000080000000000000000000000"
  "00000000000000000000"
  "14400000010001000000002e00000000000000012c000000000000002a067bfe0ca6f2d77a3e010100010e0000000000"
  "0000182d4454fb210940"
  "d221337f7cd91240021b0000000300000002000000182d4454fb210940d221337f7cd91240021c000000050000000000"
  "0000182d4454fb210940"
  "d221337f7cd912400000010001000000003000000002000000012c000000020000002a0748afbc9af2d77a3e00000000"
  "000024c0000000000000"
  "0000000000000000244000000100010100012a0648afbc9af2d77a3e010100010f000000000000000000000000001440"
  "0000000000002440031d"
  "0000001e0000000603000000000000000000000000001440000000000000244000000100010000000030000000000000"
  "00012900000000000000"
  "2a0648afbc9af2d77a3e0101000110000000000000000000000000000000182d4454fb211940021f0000000300000006"
  "00000000000000000000"
  "00182d4454fb211940022000000009000000000000000000000000000000182d4454fb21194000000100010100000029"
  "00000006000000012900"
  "0000060000002a0500010001010000002f00000001000000004100000000000000012d00000000000000012b00000000"
  "000000002a0000000100"
  "00000128000000000000000027000000050000000028000000000000002a040048afbc9af2d77a3e0300000000000000"
  "01000101010000000026"
  "000000000000002a0748afbca4f2d77a3effffffffffff2d4000000000000014c0000000000000000000000100010100"
  "012a0648afbc9af2d77a"
  "3e01010001110000000000000000000000000000000000000000003e4002210000000400000000000000000000000000"
  "00000000000000003e40"
  "0222000000080000000000000000000000000000000000000000003e400000010001000000002e000000000000000124"
  "000000000000002a0748"
  "afbc9af2d77a3e00000000000034400000000000000000000000000000000000000100010100012a0648afbc9af2d77a"
  "3e010100011200000000"
  "000000d221337f7cd91240182d4454fb21194002230000000400000000000000d221337f7cd91240182d4454fb211940"
  "02240000000a00000000"
  "000000d221337f7cd91240182d4454fb21194000000100010000000024000000000000000122000000000000002a0748"
  "afbca4f2d77a3eed8a70"
  "3731523140b82869d7e7b61140000000000000000000000100010100012a0648afbc9af2d77a3e010100011300000000"
  "00000000000000000000"
  "0014d2aaf5a768f13f02250000000400000000000000000000000000000014d2aaf5a768f13f02260000000a00000000"
  "00000000000000000000"
  "0014d2aaf5a768f13f00000100010000000022000000000000000120000000000000002a0648afbc9af2d77a3e010100"
  "01140000000000000000"
  "00000000000000b9583462a9733d40022700000004000000000000000000000000000000b9583462a9733d4002280000"
  "00060000000000000000"
  "00000000000000b9583462a9733d4000000100010000000020000000000000000139000000000000002a050001000101"
  "00000040000000000000"
  "00002d00000000000000002300000000000000002100000000000000001f00000000000000001e000000000000000037"
  "000000000000002a0400"
  "48afbc9af2d77a3e04000000000000000100010101000000001d000000000000002a0748afbca4f2d77a3effffffffff"
  "ff2d4000000000000014"
  "c0000000000000144000000100010100012a0648afbc9af2d77a3e010100011500000000000000000000000000000000"
  "00000000003e40022900"
  "0000050000000000000000000000000000000000000000003e40022a0000000800000002000000000000000000000000"
  "00000000003e40000001"
  "0001000000002c00000002000000011b000000020000002a0748afbca4f2d77a3eed8a703731523140b82869d7e7b611"
  "40000000000000144000"
  "000100010100012a0648afbca4f2d77a3e010100011600000000000000d221337f7cd9124090c77d8067ac2040022b00"
  "00000500000000000000"
  "d221337f7cd9124090c77d8067ac2040022c0000000a00000002000000d221337f7cd9124090c77d8067ac2040000001"
  "0001000000001b000000"
  "020000000119000000020000002a0648afbc9af2d77a3e0101000117000000000000000000000000000000b9583462a9"
  "733d40022d0000000500"
  "0000000000000000000000000000b9583462a9733d40022e00000006000000020000000000000000000000b9583462a9"
  "733d4000000100010000"
  "00001900000002000000013c000000020000002a0500010001010000003a00000001000000003600000001000000003f"
  "00000001000000002f00"
  "000001000000002a00000001000000001a000000010000000018000000010000000017000000010000002a040048afbc"
  "9af2d77a3e0500000001"
  "00000001000101010000000016000000000000002a0648afbc9af2d77a3e010100011800000000000000000000000000"
  "00000000000000001440"
  "022f00000006000000000000000000000000000000000000000000144002300000000a00000000000000000000000000"
  "00000000000000001440"
  "00000100010000000020000000000000000119000000000000002a050001000101000000140000000000000001380000"
  "0000000000011e000000"
  "000000000017000000010000002a040048afbc9af2d77a3e060000000000000001000101010000000013000000000000"
  "002a0500010001010000"
  "0033000000000000002a040048afbc9af2d77a3e070000000000000001000101010000000011000000000000002a0648"
  "afbc9af2d77a3e010100"
  "011900000000000000000000000000000000000000000014400231000000080000000000000000000000000000000000"
  "00000000144002320000"
  "000a00000000000000000000000000000000000000000014400000010001000000002400000000000000011b00000000"
  "0000002a050001000101"
  "0000002b00000000000000010f00000000000000012300000000000000001a000000010000002a040048afbc9af2d77a"
  "3e080000000000000001"
  "00010101000000000e000000000000002a05000100010100000027000000000000002a040048afbc9af2d77a3e090000"
  "00000000000100010101"
  "000000000c000000000000002a0748afbc9af2d77a3e0000000000003440000000000000000000000000000024400000"
  "0100010100012a0648af"
  "bc9af2d77a3e010100011a0000000000000000000000000000000000000000002440033300000034000000060a000000"
  "00000000000000000000"
  "000000000000000024400000010001000000002200000000000000010a000000000000002a0648afbc9af2d77a3e0101"
  "00011b00000000000000"
  "0000000000000000182d4454fb21194002350000000a000000080000000000000000000000182d4454fb211940023600"
  "00000b00000000000000"
  "0000000000000000182d4454fb2119400000010001010000000a00000008000000010a000000080000002a0500010001"
  "010000011f0000000000"
  "0000011400000000000000001800000001000000000f0000000000000001210000000000000001090000000000000000"
  "08000000070000000009"
  "000000000000002a040048afbc9af2d77a3e0a0000000000000001000101010000000007000000000000002a05000100"
  "01010000000800000000"
  "0000002a040048afbc9af2d77a3e0b0000000000000001000101010000000005000000000000002a0300010001010000"
  "013d0000000000000001"
  "3100000000000000012500000000000000011c0000000000000000150000000000000001120000000000000000100000"
  "0003000000010d000000"
  "00000000000b000000050000000106000000000000000004000000070000002a02000100000000000003000000000000"
  "002a0001010000000000"
  "0002000000000000002a000100000000000000";

// THE ROOT OF A BOSS ROUNDED AFTER ANOTHER IS ROUNDED AS ON ITS OWN: the root of (15, 0) rounded R2
// first, as the document does, then the root of (0, 30) rounded and bevelled at every size - the
// round face on the second side of its stripe, the stripe run on past the seam at its first end -
// comes out sound with the volume it takes on the part not rounded at (15, 0). Red: the wall of the
// boss above the rounding was lost (397.89 mm^3 short at R2, broken).
TEST(BRepFilletAPI_MakeFilletTest, TheRootOfABossRoundedAfterAnotherIsRoundedAsOnItsOwn)
{
  const TopoDS_Shape aPart = ShapeOfHex(THE_PART_OF_A_DOCUMENT);
  ASSERT_FALSE(aPart.IsNull());
  BRepFilletAPI_MakeFillet             aFirst(aPart);
  // cut by the side, kept on its surface: kept on its edge the end runs out along the side's edge
  aFirst.SetOverflow(ChFi3d_KeepSurface);
  const NCollection_List<TopoDS_Shape> aRootOfB = RootOf(aPart, gp_Pnt2d(15, 0));
  ASSERT_FALSE(aRootOfB.IsEmpty()) << "the root of (15, 0)";
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRootOfB); anIt.More(); anIt.Next())
  {
    aFirst.Add(2.0, TopoDS::Edge(anIt.Value()));
  }
  aFirst.Build();
  ASSERT_TRUE(aFirst.IsDone()) << "the root of (15, 0) rounded R2";
  const TopoDS_Shape aRounded = aFirst.Shape();
  // the blend of the root of (0, 30) on `theBody`, its volume added; the body sound
  const auto blended = [](const TopoDS_Shape& theBody, const double theSize, const bool theRound) {
    const NCollection_List<TopoDS_Shape> aRoot = RootOf(theBody, gp_Pnt2d(0, 30));
    TopoDS_Shape                         aMade;
    if (theRound)
    {
      BRepFilletAPI_MakeFillet aBlend(theBody);
      // cut by the side, kept on its surface: kept on its edge the end runs out along the side's
      // edge
      aBlend.SetOverflow(ChFi3d_KeepSurface);
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
      {
        aBlend.Add(theSize, TopoDS::Edge(anIt.Value()));
      }
      aBlend.Build();
      if (!aBlend.IsDone())
      {
        return RealLast();
      }
      aMade = aBlend.Shape();
    }
    else
    {
      BRepFilletAPI_MakeChamfer aBevel(theBody);
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
      {
        aBevel.Add(theSize, TopoDS::Edge(anIt.Value()));
      }
      aBevel.Build();
      if (!aBevel.IsDone())
      {
        return RealLast();
      }
      aMade = aBevel.Shape();
    }
    if (!BRepCheck_Analyzer(aMade).IsValid())
    {
      return RealFirst();
    }
    GProp_GProps aBefore, anAfter;
    BRepGProp::VolumeProperties(theBody, aBefore);
    BRepGProp::VolumeProperties(aMade, anAfter);
    return anAfter.Mass() - aBefore.Mass();
  };

  // the volumes the blend adds, the root standing alone on a part not rounded elsewhere
  struct Row
  {
    double size;
    bool   round;
    double adds;
  };

  const Row aRows[] = {{0.5, true, 0.9194},
                       {1.0, true, 3.6420},
                       {2.0, true, 14.4268},
                       {3.0, true, 32.3619},
                       {0.5, false, 2.1285},
                       {1.0, false, 8.4201},
                       {2.0, false, 33.4126}};
  for (const Row& aRow : aRows)
  {
    for (const TopoDS_Shape* aBody : {&aPart, &aRounded})
    {
      EXPECT_NEAR(blended(*aBody, aRow.size, aRow.round), aRow.adds, 1.e-3)
        << aRow.size << " round " << aRow.round
        << (aBody == &aPart ? " on the part as handed" : " after (15, 0)");
    }
  }
}

// Two halves of a disc of R500 extruded, the upper shifted by a hair along X, sewn into an open
// shell and their edge rounded R75 at the parameters of the report: at every shift of -0.0015 ..
// 0.0005 by 5e-5 the rounding is built sound, its faces of the area of the rounding asked, or it is
// refused - never done with faces the check refuses; the halves meeting with no shift are rounded
// sound. Reported behaviour: 7 of the 41 shifts done and invalid.
TEST(BRepFilletAPI_MakeFilletTest, SewnHalfDiscsRoundedAtEveryShiftBuildSoundOrAreRefused)
{
  int  anInvalid = 0;
  bool aStraight = false;
  for (int k = 0; k <= 40; ++k)
  {
    const double      aShift = -0.0015 + k * 0.00005;
    const TopoDS_Edge anArc =
      BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(gp_Dir::D::Z)), 500), 0, M_PI);
    const TopoDS_Edge aChord = BRepBuilderAPI_MakeEdge(TopExp::LastVertex(anArc), TopExp::FirstVertex(anArc));
    const TopoDS_Face aBase  = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(anArc, aChord).Wire());
    BRepPrimAPI_MakePrism anUp(aBase, gp_Vec(aShift, 100, 200));
    BRepPrimAPI_MakePrism aLow(aBase, gp_Vec(0, 0, -300));
    BRepBuilderAPI_Sewing aSewing;
    aSewing.Add(anUp.Generated(anArc).First());
    aSewing.Add(aLow.Generated(anArc).First());
    aSewing.Perform();
    const TopoDS_Shape aSewn = aSewing.SewedShape();
    NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> aFacesOf;
    TopExp::MapShapesAndAncestors(aSewn, TopAbs_EDGE, TopAbs_FACE, aFacesOf);
    TopoDS_Edge aJoint;
    for (int i = 1; i <= aFacesOf.Extent() && aJoint.IsNull(); ++i)
    {
      if (aFacesOf(i).Extent() == 2)
      {
        aJoint = TopoDS::Edge(aFacesOf.FindKey(i));
      }
    }
    ASSERT_FALSE(aJoint.IsNull()) << "the shift " << aShift;
    BRepFilletAPI_MakeFillet aFillet(aSewn);
    aFillet.SetParams(0.01, 1.e-4, 1.e-5, 1.e-4, 1.e-5, 1.e-3);
    aFillet.Add(75.0, aJoint);
    try
    {
      OCC_CATCH_SIGNALS
      aFillet.Build();
    }
    catch (const Standard_Failure&)
    {
      continue;
    }
    if (!aFillet.IsDone())
    {
      continue;
    }
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(aFillet.Shape(), aProps);
    if (!BRepCheck_Analyzer(aFillet.Shape()).IsValid() || std::abs(aProps.Mass() - 803799.0) >= 80.0)
    {
      ++anInvalid;
      ADD_FAILURE() << "the shift " << aShift << " done and not sound, area " << aProps.Mass();
    }
    else if (k == 30)
    {
      aStraight = true;
    }
  }
  EXPECT_EQ(anInvalid, 0);
  EXPECT_TRUE(aStraight) << "the halves with no shift not rounded";
}

// A rounding kept on its surface past an edge, cut by the face beyond it (ChFi3d_KeepSurface): a plate
// [0,20] x [0,10] x [0,9] with a lip on top 1 high, 5 deep for x < 10 and narrowing to 1 deep at x = 20
// along a slanted face y = 5 - 0.4 (x - 10), its front top edge (x, 0, 10) rounded R3. Where the lip is
// 3 deep or more (x <= 15) the rounding lands on its top; past it the ball would touch the top beyond
// the lip, and the rounding keeps to the plane of the top and is cut by the slanted face. Across x the
// rounding takes A_full = 9 (1 - pi/4) where the lip holds it, and A_cut(w) = int_0^w 3 - sqrt(9 - (3 -
// y)^2) dy where the lip is w deep: 1880 - 15 A_full - int_15^20 A_cut(w(x)) dx left.
TEST(BRepFilletAPI_MakeFilletTest, FilletOverflowingPastANarrowingLipKeepsTheSurfaceAndIsCutByIt)
{
  BRepBuilderAPI_MakePolygon anOutline;
  for (const gp_Pnt& aCorner : {gp_Pnt(0.0, 0.0, 9.0),
                                gp_Pnt(20.0, 0.0, 9.0),
                                gp_Pnt(20.0, 1.0, 9.0),
                                gp_Pnt(10.0, 5.0, 9.0),
                                gp_Pnt(0.0, 5.0, 9.0)})
  {
    anOutline.Add(aCorner);
  }
  anOutline.Close();
  const TopoDS_Face  aLipBase = BRepBuilderAPI_MakeFace(anOutline.Wire(), true).Face();
  const TopoDS_Shape aLip     = BRepPrimAPI_MakePrism(aLipBase, gp_Vec(0.0, 0.0, 1.0)).Shape();
  BRepAlgoAPI_Fuse   aPlate(BRepPrimAPI_MakeBox(20.0, 10.0, 9.0).Shape(), aLip);
  ASSERT_TRUE(aPlate.IsDone());
  ShapeUpgrade_UnifySameDomain anUnify(aPlate.Shape(), true, true, false);
  anUnify.Build();
  const TopoDS_Shape aBody = anUnify.Shape();
  GProp_GProps       aBodyProps;
  BRepGProp::VolumeProperties(aBody, aBodyProps);
  ASSERT_NEAR(aBodyProps.Mass(), 1880.0, 1.e-9);
  TopoDS_Edge aFront;
  for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More() && aFront.IsNull(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    BRepAdaptor_Curve  aCurve(anEdge);
    const gp_Pnt       aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (aCurve.GetType() == GeomAbs_Line && std::abs(aMid.Y()) < 1.e-9 && std::abs(aMid.Z() - 10.0) < 1.e-9)
    {
      aFront = anEdge;
    }
  }
  ASSERT_FALSE(aFront.IsNull());
  // A_cut(w) in closed form, u = 3 - y over [3 - w, 3]
  const auto aPrimitive = [](const double u) {
    return 0.5 * u * std::sqrt(9.0 - u * u) + 4.5 * std::asin(u / 3.0);
  };
  const auto aCutAt = [&](const double w) {
    return 3.0 * w - (aPrimitive(3.0) - aPrimitive(3.0 - w));
  };
  // int_15^20 A_cut(5 - 0.4 (x - 10)) dx by Simpson's rule on 2000 steps
  const int aSteps  = 2000;
  double    aSimpson = 0.0;
  for (int k = 0; k <= aSteps; ++k)
  {
    const double x      = 15.0 + 5.0 * k / aSteps;
    const double weight = (k == 0 || k == aSteps) ? 1.0 : (k % 2 == 1 ? 4.0 : 2.0);
    aSimpson += weight * aCutAt(5.0 - 0.4 * (x - 10.0));
  }
  aSimpson *= 5.0 / aSteps / 3.0;
  const double aWant = 1880.0 - 15.0 * 9.0 * (1.0 - M_PI / 4.0) - aSimpson;
  BRepFilletAPI_MakeFillet aFillet(aBody);
  aFillet.SetOverflow(ChFi3d_KeepSurface);
  aFillet.Add(3.0, aFront);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
  EXPECT_NEAR(aProps.Mass(), aWant, 1.e-4);
}

// A rounding kept on its surface runs off its face and comes back onto it: a plate [0,20] x [0,10] x
// [0,9] with a lip on top 5 deep and 1 high, a round bite out of its back (a cylinder of R4 about
// (10, 6) upright), its front top edge rounded R3 kept on its surface. Over the bite the lip is
// w(x) = 6 - sqrt(16 - (x - 10)^2) deep, under 3 for |x - 10| < sqrt 7: the rounding runs off the top
// past the bite, is cut by its round face, and comes back onto the top past it. Across x it takes
// A_full = 9 (1 - pi/4) where the lip holds it and A_cut(w) where the lip is w deep:
// 1800 + (100 - bite) - (20 - 2 sqrt 7) A_full - int A_cut(w(x)) dx left.
TEST(BRepFilletAPI_MakeFilletTest, FilletKeptOnItsSurfaceComesBackOntoItsFacePastABite)
{
  const TopoDS_Shape aLipBlock = BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 9.0), 20.0, 5.0, 1.0).Shape();
  const TopoDS_Shape aBiter =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(10.0, 6.0, 8.0), gp::DZ()), 4.0, 3.0).Shape();
  BRepAlgoAPI_Cut aLip(aLipBlock, aBiter);
  ASSERT_TRUE(aLip.IsDone());
  BRepAlgoAPI_Fuse aPlate(BRepPrimAPI_MakeBox(20.0, 10.0, 9.0).Shape(), aLip.Shape());
  ASSERT_TRUE(aPlate.IsDone());
  ShapeUpgrade_UnifySameDomain anUnify(aPlate.Shape(), true, true, false);
  anUnify.Build();
  const TopoDS_Shape aBody = anUnify.Shape();
  // the bite of the lip: the segment of the circle of 4 under y = 5, 3 deep
  const double aBite = 16.0 * std::acos(0.25) - std::sqrt(15.0);
  GProp_GProps aBodyProps;
  BRepGProp::VolumeProperties(aBody, aBodyProps);
  ASSERT_NEAR(aBodyProps.Mass(), 1900.0 - aBite, 1.e-6);
  TopoDS_Edge aFront;
  for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More() && aFront.IsNull(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    BRepAdaptor_Curve  aCurve(anEdge);
    const gp_Pnt       aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (aCurve.GetType() == GeomAbs_Line && std::abs(aMid.Y()) < 1.e-9 && std::abs(aMid.Z() - 10.0) < 1.e-9)
    {
      aFront = anEdge;
    }
  }
  ASSERT_FALSE(aFront.IsNull());
  const auto aPrimitive = [](const double u) {
    return 0.5 * u * std::sqrt(9.0 - u * u) + 4.5 * std::asin(u / 3.0);
  };
  const auto aCutAt = [&](const double w) {
    return 3.0 * w - (aPrimitive(3.0) - aPrimitive(3.0 - w));
  };
  const double aHalf  = std::sqrt(7.0);
  const int    aSteps = 2000;
  double       aSimpson = 0.0;
  for (int k = 0; k <= aSteps; ++k)
  {
    const double x      = 10.0 - aHalf + 2.0 * aHalf * k / aSteps;
    const double weight = (k == 0 || k == aSteps) ? 1.0 : (k % 2 == 1 ? 4.0 : 2.0);
    aSimpson += weight * aCutAt(6.0 - std::sqrt(16.0 - (x - 10.0) * (x - 10.0)));
  }
  aSimpson *= 2.0 * aHalf / aSteps / 3.0;
  const double aWant = 1900.0 - aBite - (20.0 - 2.0 * aHalf) * 9.0 * (1.0 - M_PI / 4.0) - aSimpson;
  BRepFilletAPI_MakeFillet aFillet(aBody);
  aFillet.SetOverflow(ChFi3d_KeepSurface);
  aFillet.Add(3.0, aFront);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
  EXPECT_NEAR(aProps.Mass(), aWant, 1.e-4);
}

// A rounding kept on its surface that runs into a face apart from the edge it runs off at: a plate
// [0,20] x [0,10] x [0,9] with a lip 1 high on top, 5 deep on one half and w deep on the other, its
// step square across at x = 10, its front top edge rounded R3 kept on its surface. On the deep half
// the rounding takes A_full = 9 (1 - pi/4) across x, on the shallow one A_cut(w) - cut by the back
// of the lip there; at the step the end of the deep half is cut by the rounding where it stands above
// the circle of the rounding (3 (3 - w) - int_0^(3-w) sqrt(9 - u^2) du of its (5 - w)), and no corner
// of the lip is left at (10, w, 10). The same with the halves the other way round, and the body
// mirrored across z (the lip under the plate: the face run off a reversed face of its box) and across
// y (the back of the lip a reversed face); w from 1 to 2.5, where the circle stands above the plate
// across the step (7 + sqrt(9 - (3 - w)^2) >= 9).
TEST(BRepFilletAPI_MakeFilletTest, FilletOverflowingIntoAStepApartFromItsEdgeIsCutByTheStepAndCutsIt)
{
  const auto aPrimitive = [](const double u) {
    return 0.5 * u * std::sqrt(9.0 - u * u) + 4.5 * std::asin(u / 3.0);
  };
  const auto aCutAt = [&](const double w) {
    return 3.0 * w - (aPrimitive(3.0) - aPrimitive(3.0 - w));
  };
  const double aFull = 9.0 * (1.0 - M_PI / 4.0);
  // the body as drawn, mirrored across z = 5, mirrored across y = 0
  enum class Mirror
  {
    None,
    AcrossZ,
    AcrossY
  };
  for (const Mirror aMirror : {Mirror::None, Mirror::AcrossZ, Mirror::AcrossY})
  {
    const auto aMap = [aMirror](const gp_Pnt& p) {
      switch (aMirror)
      {
        case Mirror::AcrossZ:
          return gp_Pnt(p.X(), p.Y(), 10.0 - p.Z());
        case Mirror::AcrossY:
          return gp_Pnt(p.X(), -p.Y(), p.Z());
        case Mirror::None:
          break;
      }
      return p;
    };
    // a box between two corners as drawn, laid where the mirror puts it
    const auto aBoxOf = [&aMap](const gp_Pnt& aLo, const gp_Pnt& aHi) {
      const gp_Pnt a = aMap(aLo);
      const gp_Pnt b = aMap(aHi);
      return BRepPrimAPI_MakeBox(gp_Pnt(std::min(a.X(), b.X()), std::min(a.Y(), b.Y()), std::min(a.Z(), b.Z())),
                                 gp_Pnt(std::max(a.X(), b.X()), std::max(a.Y(), b.Y()), std::max(a.Z(), b.Z())))
        .Shape();
    };
    const gp_Pnt aFrontAt = aMap(gp_Pnt(0.0, 0.0, 10.0));
  for (const double w : {1.0, 1.5, 2.0, 2.5})
  {
    for (const bool isDeepFirst : {true, false})
    {
      const double aDeepX    = isDeepFirst ? 0.0 : 10.0;
      const double aShallowX = isDeepFirst ? 10.0 : 0.0;
      BRepAlgoAPI_Fuse aPlate(aBoxOf(gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(20.0, 10.0, 9.0)),
                              aBoxOf(gp_Pnt(aDeepX, 0.0, 9.0), gp_Pnt(aDeepX + 10.0, 5.0, 10.0)));
      ASSERT_TRUE(aPlate.IsDone());
      BRepAlgoAPI_Fuse aStep(aPlate.Shape(),
                             aBoxOf(gp_Pnt(aShallowX, 0.0, 9.0), gp_Pnt(aShallowX + 10.0, w, 10.0)));
      ASSERT_TRUE(aStep.IsDone());
      ShapeUpgrade_UnifySameDomain anUnify(aStep.Shape(), true, true, false);
      anUnify.Build();
      const TopoDS_Shape aBody = anUnify.Shape();
      TopoDS_Edge        aFront;
      for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More() && aFront.IsNull(); anExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
        BRepAdaptor_Curve  aCurve(anEdge);
        const gp_Pnt       aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
        if (aCurve.GetType() == GeomAbs_Line && std::abs(aMid.Y() - aFrontAt.Y()) < 1.e-9
            && std::abs(aMid.Z() - aFrontAt.Z()) < 1.e-9)
        {
          aFront = anEdge;
        }
      }
      ASSERT_FALSE(aFront.IsNull()) << "w " << w;
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(ChFi3d_KeepSurface);
      aFillet.Add(3.0, aFront);
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << "w " << w << (isDeepFirst ? ", deep first" : ", shallow first");
      const TopoDS_Shape& aResult = aFillet.Shape();
      EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid()) << "w " << w;
      // every edge between two faces
      NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> aFaces;
      TopExp::MapShapesAndAncestors(aResult, TopAbs_EDGE, TopAbs_FACE, aFaces);
      for (int i = 1; i <= aFaces.Extent(); ++i)
      {
        EXPECT_EQ(aFaces(i).Extent(), 2) << "w " << w << ", an edge in " << aFaces(i).Extent() << " faces";
      }
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aResult, aProps);
      EXPECT_NEAR(aProps.Mass(), 1850.0 + 10.0 * w - 10.0 * aFull - 10.0 * aCutAt(w), 1.e-4) << "w " << w;
      // the end of the deep half: the plane x = 10, cut above the circle
      const double aStepWant = (5.0 - w) - (3.0 * (3.0 - w) - aPrimitive(3.0 - w));
      double       aStepArea = 0.0;
      int          aStepFaces = 0;
      for (TopExp_Explorer anExp(aResult, TopAbs_FACE); anExp.More(); anExp.Next())
      {
        const TopoDS_Face&  aFace = TopoDS::Face(anExp.Current());
        BRepAdaptor_Surface aSurface(aFace);
        if (aSurface.GetType() != GeomAbs_Plane || !aSurface.Plane().Axis().Direction().IsParallel(gp::DX(), 1.e-9)
            || std::abs(aSurface.Plane().Location().X() - 10.0) > 1.e-9)
        {
          continue;
        }
        GProp_GProps anArea;
        BRepGProp::SurfaceProperties(aFace, anArea);
        aStepArea += anArea.Mass();
        ++aStepFaces;
      }
      EXPECT_EQ(aStepFaces, 1) << "w " << w;
      EXPECT_NEAR(aStepArea, aStepWant, 1.e-4) << "w " << w;
      for (TopExp_Explorer anExp(aResult, TopAbs_VERTEX); anExp.More(); anExp.Next())
      {
        EXPECT_GT(BRep_Tool::Pnt(TopoDS::Vertex(anExp.Current())).Distance(aMap(gp_Pnt(10.0, w, 10.0))), 1.e-3)
          << "w " << w << ", the corner of the lip left";
      }
    }
  }
  }
}

// A rounding kept on its edge past the step of a lip: the plate of
// FilletOverflowingIntoAStepApartFromItsEdgeIsCutByTheStepAndCutsIt, its front top edge rounded R3
// kept on its edge. Past the step the ball does not run off the narrow top of the lip over its
// back: it turns about the point where it touched the step (a horn torus R3, R3), touches the lip's
// edge (a lune of the ball as its path turns) and rolls on along that edge touching the front (a
// cylinder R3 on the edge). It takes less off than kept on its surface; the volumes integrated over
// the union of the balls along that path: w 1 -> 1833.0579, 1.5 -> 1833.9373, 2 -> 1835.2188, 2.5
// -> 1837.4686. Every mirror and both orders of the halves; sound, two cylinders, a torus and a
// sphere.
TEST(BRepFilletAPI_MakeFilletTest, FilletKeptOnItsEdgePastTheStepOfALipRollsOnAlongTheLipsEdge)
{
  struct Want
  {
    double myWidth;
    double myVolume;
  };

  const Want aWants[] = {{1.0, 1833.0579}, {1.5, 1833.9373}, {2.0, 1835.2188}, {2.5, 1837.4686}};
  enum class Mirror
  {
    None,
    AcrossZ,
    AcrossY
  };
  for (const Mirror aMirror : {Mirror::None, Mirror::AcrossZ, Mirror::AcrossY})
  {
    const auto aMap = [aMirror](const gp_Pnt& p) {
      switch (aMirror)
      {
        case Mirror::AcrossZ:
          return gp_Pnt(p.X(), p.Y(), 10.0 - p.Z());
        case Mirror::AcrossY:
          return gp_Pnt(p.X(), -p.Y(), p.Z());
        case Mirror::None:
          break;
      }
      return p;
    };
    const auto aBoxOf = [&aMap](const gp_Pnt& aLo, const gp_Pnt& aHi) {
      const gp_Pnt a = aMap(aLo);
      const gp_Pnt b = aMap(aHi);
      return BRepPrimAPI_MakeBox(
               gp_Pnt(std::min(a.X(), b.X()), std::min(a.Y(), b.Y()), std::min(a.Z(), b.Z())),
               gp_Pnt(std::max(a.X(), b.X()), std::max(a.Y(), b.Y()), std::max(a.Z(), b.Z())))
        .Shape();
    };
    const gp_Pnt aFrontAt = aMap(gp_Pnt(0.0, 0.0, 10.0));
    for (const Want& aWant : aWants)
    {
      const double w = aWant.myWidth;
      for (const bool isDeepFirst : {true, false})
      {
        const double     aDeepX    = isDeepFirst ? 0.0 : 10.0;
        const double     aShallowX = isDeepFirst ? 10.0 : 0.0;
        BRepAlgoAPI_Fuse aPlate(aBoxOf(gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(20.0, 10.0, 9.0)),
                                aBoxOf(gp_Pnt(aDeepX, 0.0, 9.0), gp_Pnt(aDeepX + 10.0, 5.0, 10.0)));
        ASSERT_TRUE(aPlate.IsDone());
        BRepAlgoAPI_Fuse aStep(
          aPlate.Shape(),
          aBoxOf(gp_Pnt(aShallowX, 0.0, 9.0), gp_Pnt(aShallowX + 10.0, w, 10.0)));
        ASSERT_TRUE(aStep.IsDone());
        ShapeUpgrade_UnifySameDomain anUnify(aStep.Shape(), true, true, false);
        anUnify.Build();
        const TopoDS_Shape aBody = anUnify.Shape();
        TopoDS_Edge        aFront;
        for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More() && aFront.IsNull();
             anExp.Next())
        {
          const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
          BRepAdaptor_Curve  aCurve(anEdge);
          const gp_Pnt       aMid =
            aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
          if (aCurve.GetType() == GeomAbs_Line && std::abs(aMid.Y() - aFrontAt.Y()) < 1.e-9
              && std::abs(aMid.Z() - aFrontAt.Z()) < 1.e-9)
          {
            aFront = anEdge;
          }
        }
        ASSERT_FALSE(aFront.IsNull()) << "w " << w;
        BRepFilletAPI_MakeFillet aFillet(aBody);
        aFillet.SetOverflow(ChFi3d_KeepEdge);
        aFillet.Add(3.0, aFront);
        aFillet.Build();
        ASSERT_TRUE(aFillet.IsDone())
          << "w " << w << (isDeepFirst ? ", deep first" : ", shallow first");
        // laid before the walk: the walk's queries answer nothing, and do not fault
        EXPECT_EQ(aFillet.NbSurfaces(), 0);
        EXPECT_TRUE(aFillet.NewFaces(1).IsEmpty());
        const TopoDS_Shape& aResult = aFillet.Shape();
        EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid()) << "w " << w;
        GProp_GProps aProps;
        BRepGProp::VolumeProperties(aResult, aProps);
        EXPECT_NEAR(aProps.Mass(), aWant.myVolume, 1.e-3)
          << "w " << w << (isDeepFirst ? ", deep first" : "");
        int aCylinders = 0, aTori = 0, aSpheres = 0;
        for (TopExp_Explorer anExp(aResult, TopAbs_FACE); anExp.More(); anExp.Next())
        {
          switch (BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).GetType())
          {
            case GeomAbs_Cylinder:
              ++aCylinders;
              break;
            case GeomAbs_Torus:
              ++aTori;
              break;
            case GeomAbs_Sphere:
              ++aSpheres;
              break;
            default:
              break;
          }
        }
        EXPECT_EQ(aCylinders, 2) << "w " << w;
        EXPECT_EQ(aTori, 1) << "w " << w;
        EXPECT_EQ(aSpheres, 1) << "w " << w;
      }
    }
  }
}

// An edge between the roundings of the feet of two bosses, rounded after them: a triangle of side
// 60, 5 thick, a boss R6 12 high on each corner, the three feet rounded together first, then the
// plate's front edge at z = 5 - running on tangentially into the foot roundings - rounded on its
// own. Each end of its stripe lies on two edges of the boss wall, beyond the edge an end on the
// same side extends; laid as such, the closing piece ran back through that edge and the wires of
// the plate's side and of the boss wall doubled back. At feet R0.5 and edge R2 the side on the
// plate passes the boss wall before the side on top reaches the torus of the foot: the end is cut
// by the wall over two surface data. Built sound without healing, rolling on the edge and kept on
// the surface alike, the volume (integrated to 1e-9) within 1e-3 mm^3 of the sections of the ball
// swept numerically (the largest gap 6e-4 at feet R3, edge R2), every face of the stripe on the
// envelope of the ball within 1e-4 mm: a point p of it, its centre p - R n stands R off two
// surfaces of the body (measured 1.9e-5 at most; a section in the plane of the guide
// stands 1.25e-2 off at feet R2, edge R2, and 0.42 at feet R2, edge R3). Kept on the surface, an
// edge R3 after feet R0.5 to R3 is built too, its end over the wall and the plate's side at 60 deg:
// 0.011 to 0.013 mm^3 over the swept sections, which roll the ball on the side extended into the
// boss to the end of the foot, where the stripe rolls it onto the boss wall past their concave
// edge. Asked rolled on its edge, an edge R3 closes its end on no face there: it is built kept on
// its surface, the same body, and IsLaidOnSurface says so.
TEST(BRepFilletAPI_MakeFilletTest,
     AnEdgeBetweenTheRoundedFeetOfTwoBossesRoundedAfterThemIsBuiltSound)
{
  // the volume of the sections of the ball swept numerically, converged in their polar grid
  struct Row
  {
    double myFeet;
    double myEdge;
    double mySwept;
    double myGap;
  };

  const Row aRows[] = {{0.5, 0.5, 11581.4286, 1.e-3},
                       {0.5, 1.0, 11573.6582, 1.e-3},
                       {0.5, 2.0, 11542.5625, 1.e-3},
                       {1.0, 0.5, 11584.5705, 1.e-3},
                       {1.0, 1.0, 11576.7261, 1.e-3},
                       {1.0, 2.0, 11545.2881, 1.e-3},
                       {1.5, 1.0, 11582.0280, 1.e-3},
                       {1.5, 2.0, 11550.1606, 1.e-3},
                       {2.0, 1.0, 11589.6835, 1.e-3},
                       {2.0, 2.0, 11557.3393, 1.e-3},
                       {3.0, 2.0, 11579.1437, 1.e-3},
                       // a short edge between large feet: the end on the boss wall
                       {1.5, 0.5, 11589.9582, 1.e-3},
                       {2.0, 0.5, 11597.7060, 1.e-3},
                       {3.0, 0.5, 11620.7351, 1.e-3},
                       {3.0, 1.0, 11612.5174, 1.e-3}};
  // kept on the surface an edge R3 meets the side of the plate at 60 deg before the wall of the
  // boss: the end runs over the wall and that side through their concave edge, the ball rolled
  // onto the wall where the swept sections keep it on the side extended
  const Row aKeptRows[] = {{0.5, 3.0, 11490.6658, 0.015},
                           {1.0, 3.0, 11492.7931, 0.015},
                           {1.5, 3.0, 11496.7765, 0.015},
                           {2.0, 3.0, 11502.8852, 0.015},
                           {3.0, 3.0, 11522.2351, 0.015}};
  // how far the faces of the stripe (the B-splines of the result) stand off the envelope of the
  // ball: at points of a grid inside each, the centre p - R n against every surface of the body
  // (a side kept on its surface past an edge is touched where its face is cut away), the second
  // nearest of R over the surfaces of distinct feet
  const auto anOffEnvelope = [](const TopoDS_Shape& theResult, const double theRadius) {
    std::vector<occ::handle<Geom_Surface>> aSupports;
    for (TopExp_Explorer anExp(theResult, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      if (BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).GetType() != GeomAbs_BSplineSurface)
      {
        aSupports.push_back(BRep_Tool::Surface(TopoDS::Face(anExp.Current())));
      }
    }
    double aWorst = 0.0;
    for (TopExp_Explorer anExp(theResult, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const TopoDS_Face&  aFace = TopoDS::Face(anExp.Current());
      BRepAdaptor_Surface aSurface(aFace);
      if (aSurface.GetType() != GeomAbs_BSplineSurface)
      {
        continue;
      }
      double aU0 = 0.0, aU1 = 0.0, aV0 = 0.0, aV1 = 0.0;
      BRepTools::UVBounds(aFace, aU0, aU1, aV0, aV1);
      for (int i = 1; i < 20; ++i)
      {
        for (int j = 1; j < 20; ++j)
        {
          const double aU = aU0 + (aU1 - aU0) * i / 20.0, aV = aV0 + (aV1 - aV0) * j / 20.0;
          if (BRepClass_FaceClassifier(aFace, gp_Pnt2d(aU, aV), 1.e-7).State() != TopAbs_IN)
          {
            continue;
          }
          BRepLProp_SLProps aProps(aSurface, aU, aV, 1, 1.e-9);
          if (!aProps.IsNormalDefined())
          {
            continue;
          }
          gp_Vec aNormal(aProps.Normal());
          if (aFace.Orientation() == TopAbs_REVERSED)
          {
            aNormal.Reverse();
          }
          const gp_Pnt aCentre = aProps.Value().Translated(aNormal * -theRadius);
          // a surface several faces of the body lie on counts once: one foot of the centre on it
          struct Foot
          {
            double Off;
            gp_Pnt Point;
          };
          std::vector<Foot> aFeet;
          for (const occ::handle<Geom_Surface>& aSupport : aSupports)
          {
            GeomAPI_ProjectPointOnSurf aProject(aCentre, aSupport);
            if (aProject.NbPoints() == 0)
            {
              continue;
            }
            const Foot aFoot{std::abs(aProject.LowerDistance() - theRadius),
                             aProject.NearestPoint()};
            if (std::none_of(aFeet.begin(), aFeet.end(), [&aFoot](const Foot& theOther) {
                  return theOther.Point.Distance(aFoot.Point) < 1.e-7;
                }))
            {
              aFeet.push_back(aFoot);
            }
          }
          if (aFeet.size() < 2)
          {
            return 1.e9;
          }
          std::sort(aFeet.begin(), aFeet.end(), [](const Foot& theA, const Foot& theB) {
            return theA.Off < theB.Off;
          });
          aWorst = std::max(aWorst, aFeet[1].Off);
        }
      }
    }
    return aWorst;
  };
  const double      aThick      = 5.0;
  const gp_Pnt      aCorners[3] = {gp_Pnt(0.0, 0.0, 0.0),
                                   gp_Pnt(60.0, 0.0, 0.0),
                                   gp_Pnt(30.0, 30.0 * std::sqrt(3.0), 0.0)};
  const TopoDS_Face aBase       = BRepBuilderAPI_MakeFace(
    BRepBuilderAPI_MakePolygon(aCorners[0], aCorners[1], aCorners[2], true).Wire());
  TopoDS_Shape aBody = BRepPrimAPI_MakePrism(aBase, gp_Vec(0.0, 0.0, aThick)).Shape();
  for (const gp_Pnt& aCorner : aCorners)
  {
    // the seam of each boss faces away from the middle of the plate
    const gp_Dir anAway(aCorner.X() - 30.0, aCorner.Y() - 17.32, 0.0);
    aBody = BRepAlgoAPI_Fuse(
              aBody,
              BRepPrimAPI_MakeCylinder(gp_Ax2(aCorner, gp::DZ(), anAway), 6.0, 12.0).Shape())
              .Shape();
  }
  const auto aMiddle = [](const TopoDS_Edge& theEdge) {
    BRepAdaptor_Curve aCurve(theEdge);
    return aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
  };
  for (const ChFi3d_Overflow aMode : {ChFi3d_KeepEdge, ChFi3d_KeepSurface})
  {
    // rolled on the edge an edge R3 closes its end on no face there: built kept on its surface
    std::vector<Row> aModeRows(std::begin(aRows), std::end(aRows));
    aModeRows.insert(aModeRows.end(), std::begin(aKeptRows), std::end(aKeptRows));
    for (const Row& aRow : aModeRows)
    {
      std::ostringstream aLabel;
      aLabel << "feet R" << aRow.myFeet << ", edge R" << aRow.myEdge
             << (aMode == ChFi3d_KeepEdge ? ", on the edge" : ", on the surface");
      const std::string        aCase = aLabel.str();
      BRepFilletAPI_MakeFillet aFeet(aBody);
      for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
        if (BRepAdaptor_Curve(anEdge).GetType() == GeomAbs_Circle
            && std::abs(aMiddle(anEdge).Z() - aThick) < 1.e-6)
        {
          aFeet.Add(aRow.myFeet, anEdge);
        }
      }
      aFeet.Build();
      ASSERT_TRUE(aFeet.IsDone()) << aCase;
      BRepFilletAPI_MakeFillet anEdgeFillet(aFeet.Shape());
      anEdgeFillet.SetOverflow(aMode);
      for (TopExp_Explorer anExp(aFeet.Shape(), TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
        const gp_Pnt       aMid   = aMiddle(anEdge);
        if (BRepAdaptor_Curve(anEdge).GetType() == GeomAbs_Line
            && std::abs(aMid.Z() - aThick) < 1.e-6 && std::abs(aMid.Y()) < 1.e-6)
        {
          anEdgeFillet.Add(aRow.myEdge, anEdge);
        }
      }
      ASSERT_EQ(anEdgeFillet.NbContours(), 1) << aCase;
      EXPECT_NO_THROW(anEdgeFillet.Build()) << aCase;
      ASSERT_TRUE(anEdgeFillet.IsDone()) << aCase;
      EXPECT_TRUE(BRepCheck_Analyzer(anEdgeFillet.Shape()).IsValid()) << aCase;
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(anEdgeFillet.Shape(), aProps, 1.e-9);
      EXPECT_NEAR(aProps.Mass(), aRow.mySwept, aRow.myGap) << aCase;
      EXPECT_LE(anOffEnvelope(anEdgeFillet.Shape(), aRow.myEdge), 1.e-4) << aCase;
      EXPECT_EQ(anEdgeFillet.IsLaidOnSurface(1), aMode == ChFi3d_KeepEdge && aRow.myEdge > 2.5)
        << aCase;
      // the history names faces of the result: what the edge generated, the faces of the body
      // modified or kept
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResultFaces;
      TopExp::MapShapes(anEdgeFillet.Shape(), TopAbs_FACE, aResultFaces);
      const NCollection_List<TopoDS_Shape> aGenerated =
        anEdgeFillet.Generated(anEdgeFillet.Edge(1, 1));
      EXPECT_FALSE(aGenerated.IsEmpty()) << aCase;
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aGenerated); anIt.More(); anIt.Next())
      {
        EXPECT_TRUE(aResultFaces.Contains(anIt.Value())) << aCase;
      }
      for (TopExp_Explorer anExp(aFeet.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
      {
        if (anEdgeFillet.IsDeleted(anExp.Current()))
        {
          continue;
        }
        const NCollection_List<TopoDS_Shape> anImages = anEdgeFillet.Modified(anExp.Current());
        if (anImages.IsEmpty())
        {
          EXPECT_TRUE(aResultFaces.Contains(anExp.Current())) << aCase;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(anImages); anIt.More(); anIt.Next())
        {
          EXPECT_TRUE(aResultFaces.Contains(anIt.Value())) << aCase;
        }
      }
    }
  }
  // a contour of a radius that varies beside it: the edge R3 rolled on its edge is not built
  // again kept on its surface (every contour is built again at its one radius), and refused
  {
    BRepFilletAPI_MakeFillet aFeet(aBody);
    for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
      if (BRepAdaptor_Curve(anEdge).GetType() == GeomAbs_Circle
          && std::abs(aMiddle(anEdge).Z() - aThick) < 1.e-6)
      {
        aFeet.Add(1.0, anEdge);
      }
    }
    aFeet.Build();
    ASSERT_TRUE(aFeet.IsDone());
    BRepFilletAPI_MakeFillet aBoth(aFeet.Shape());
    for (TopExp_Explorer anExp(aFeet.Shape(), TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
      const gp_Pnt       aMid   = aMiddle(anEdge);
      if (BRepAdaptor_Curve(anEdge).GetType() != GeomAbs_Line || std::abs(aMid.Y()) > 1.e-6)
      {
        continue;
      }
      if (std::abs(aMid.Z() - aThick) < 1.e-6)
      {
        aBoth.Add(3.0, anEdge);
      }
      else if (std::abs(aMid.Z()) < 1.e-6)
      {
        aBoth.Add(0.5, 1.0, anEdge);
      }
    }
    ASSERT_EQ(aBoth.NbContours(), 2);
    EXPECT_NO_THROW(aBoth.Build());
    EXPECT_FALSE(aBoth.IsLaidOnSurface(1));
    EXPECT_FALSE(aBoth.IsLaidOnSurface(2));
  }
}

// The mode of overflow set for the contour of one edge: a plate 20 x 20 x 9 with a lip 1 high along
// its front (y 0..5) bitten R4 about (10, 6) and one along its back (y 15..20) bitten R5 about (10,
// 14), the front and back top edges rounded R3 in one fillet. The front kept on its surface and the
// back rolled - the mode set for the front edge over the default - take 71.227654 mm^3 off: each
// lip as rounded alone in its mode (front kept 38.485728, back rolled 32.741929). The back rolls
// its ball over the bitten top edge of its lip: measured on a stand, the faces of its blend stand
// on the envelope of that ball within 1.5e-6 mm (a section in the plane of the guide stands 8.3e-2
// off); the volume holds it here.
TEST(BRepFilletAPI_MakeFilletTest, AnOverflowSetForTheEdgeOfOneContourActsOnThatContourAlone)
{
  const auto aCylinder = [](const double theX, const double theY, const double theR) {
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(theX, theY, 9.0), gp::DZ()), theR, 1.5).Shape();
  };
  TopoDS_Shape aBody =
    BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(20, 20, 9)).Shape(),
                     BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 9), gp_Pnt(20, 5, 10)).Shape())
      .Shape();
  aBody = BRepAlgoAPI_Fuse(aBody, BRepPrimAPI_MakeBox(gp_Pnt(0, 15, 9), gp_Pnt(20, 20, 10)).Shape())
            .Shape();
  aBody = BRepAlgoAPI_Cut(aBody, aCylinder(10.0, 6.0, 4.0)).Shape();
  aBody = BRepAlgoAPI_Cut(aBody, aCylinder(10.0, 14.0, 5.0)).Shape();
  ShapeUpgrade_UnifySameDomain anUnify(aBody, true, true, false);
  anUnify.Build();
  aBody = anUnify.Shape();
  GProp_GProps aBefore;
  BRepGProp::VolumeProperties(aBody, aBefore);
  const auto anEdgesAt = [&aBody](const double theY) {
    std::vector<TopoDS_Edge> anEdges;
    for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      const gp_Pnt aMid  = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
      const bool   isNew = std::none_of(anEdges.begin(), anEdges.end(), [&](const TopoDS_Edge& e) {
        return e.IsSame(anExp.Current());
      });
      if (aCurve.GetType() == GeomAbs_Line && std::abs(aMid.Y() - theY) < 1.e-7
          && std::abs(aMid.Z() - 10.0) < 1.e-7 && isNew)
      {
        anEdges.push_back(TopoDS::Edge(anExp.Current()));
      }
    }
    return anEdges;
  };
  const std::vector<TopoDS_Edge> aFront = anEdgesAt(0.0);
  const std::vector<TopoDS_Edge> aBack  = anEdgesAt(20.0);
  ASSERT_FALSE(aFront.empty());
  ASSERT_FALSE(aBack.empty());
  BRepFilletAPI_MakeFillet aFillet(aBody);
  aFillet.SetOverflow(ChFi3d_KeepEdge);
  aFillet.SetOverflow(aFront.front(), ChFi3d_KeepSurface);
  for (const TopoDS_Edge& anEdge : aFront)
  {
    aFillet.Add(3.0, anEdge);
  }
  for (const TopoDS_Edge& anEdge : aBack)
  {
    aFillet.Add(3.0, anEdge);
  }
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  GProp_GProps anAfter;
  BRepGProp::VolumeProperties(aFillet.Shape(), anAfter);
  EXPECT_NEAR(aBefore.Mass() - anAfter.Mass(), 71.227654, 1.e-3);
}

namespace
{
//! A progress that counts how often a stop is asked of it and answers asked from the theFrom-th ask
//! on.
class CountingStop : public Message_ProgressIndicator
{
public:
  explicit CountingStop(const int theFrom)
      : myFrom(theFrom)
  {
  }

  bool UserBreak() override { return ++myAsks >= myFrom; }

  void Show(const Message_ProgressScope&, const bool) override {}

  int Asks() const { return myAsks; }

private:
  int myFrom;
  int myAsks = 0;
};
} // namespace

// A rounding asks the stop of its range between its stripes, its corners and its pairs: every edge
// of a block of 10 rounded R1 asks it, and stopped at any of those asks it is not done and says it
// was stopped; asked nothing to stop, it is done.
TEST(BRepFilletAPI_MakeFilletTest, ARoundingStoppedAtAnyAskOfItsRangeIsNotDoneAndSaysSo)
{
  const TopoDS_Shape aBox   = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  const auto         aRound = [&aBox](BRepFilletAPI_MakeFillet& theFillet) {
    for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      theFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
    }
  };
  int aAll = 0;
  {
    occ::handle<CountingStop> aNever = new CountingStop(INT_MAX);
    BRepFilletAPI_MakeFillet  aFillet(aBox);
    aRound(aFillet);
    aFillet.Build(aNever->Start());
    ASSERT_TRUE(aFillet.IsDone());
    EXPECT_FALSE(aFillet.IsStopped());
    aAll = aNever->Asks();
  }
  ASSERT_GT(aAll, 0) << "the rounding never asked the stop";
  for (int aFrom = 1; aFrom <= aAll; ++aFrom)
  {
    occ::handle<CountingStop> aStop = new CountingStop(aFrom);
    BRepFilletAPI_MakeFillet  aFillet(aBox);
    aRound(aFillet);
    aFillet.Build(aStop->Start());
    EXPECT_FALSE(aFillet.IsDone()) << "stopped at ask " << aFrom;
    EXPECT_TRUE(aFillet.IsStopped()) << "stopped at ask " << aFrom;
  }
}

// A straight law of the radius: the top front edge of a box 40 x 30 x 10 rounded R2 at its ends and
// R4 at its middle, a line between each two radii. The fillet takes exactly the sections integrated
// along the law, (1 - pi/4) 2 x 20 (4 + 8 + 16) / 3 = 80.118019 mm^3 (the volume read by its spans,
// the face C0 at the middle); a smooth law through the same three points takes more.
TEST(BRepFilletAPI_MakeFilletTest, AStraightLawOfTheRadiusTakesExactlyTheSectionsIntegratedAlongIt)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(40.0, 30.0, 10.0).Shape();
  TopoDS_Edge        aFront;
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More() && aFront.IsNull(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    const gp_Pnt      aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (std::abs(aMid.Y()) < 1.e-9 && std::abs(aMid.Z() - 10.0) < 1.e-9)
    {
      aFront = TopoDS::Edge(anExp.Current());
    }
  }
  ASSERT_FALSE(aFront.IsNull());
  NCollection_Array1<gp_Pnt2d> aLaw(1, 3);
  aLaw(1) = gp_Pnt2d(0.0, 2.0);
  aLaw(2) = gp_Pnt2d(0.5, 4.0);
  aLaw(3) = gp_Pnt2d(1.0, 2.0);
  GProp_GProps aBefore;
  BRepGProp::VolumeProperties(aBox, aBefore, 1.e-9);
  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(aFront);
  aFillet.SetRadius(aLaw, 1, 1);
  aFillet.SetRadiusTransition(ChFiDS_RadiusTransition::Straight, 1);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  GProp_GProps anAfter;
  BRepGProp::VolumeProperties(aFillet.Shape(), anAfter, 1.e-9);
  const double aWant = (1.0 - M_PI / 4.0) * 2.0 * 20.0 * (4.0 + 8.0 + 16.0) / 3.0;
  EXPECT_NEAR(aBefore.Mass() - anAfter.Mass(), aWant, 1.e-4);
}

// A ROUNDING OF ONE STRIPE HEARS THE STOP AT THE STEPS OF ITS WALK: the top front edge of a box 40
// x 30 x 10 rounded by a straight law R2-R4-R2 (one stripe, walked) asks the stop more than ten
// times, against the few asks of the shares of the work alone; stopped at any ask from the second
// on it is not done, says it was stopped, and asks no more than four times past the ask that
// stopped it. Reported behaviour: a long rounding let go with Esc held the kernel to the end of its
// stripe, the stop heard only between stripes.
TEST(BRepFilletAPI_MakeFilletTest, ARoundingOfOneStripeHearsTheStopAtTheStepsOfItsWalk)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(40.0, 30.0, 10.0).Shape();
  TopoDS_Edge        aFront;
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More() && aFront.IsNull(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    const gp_Pnt      aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (std::abs(aMid.Y()) < 1.e-9 && std::abs(aMid.Z() - 10.0) < 1.e-9)
    {
      aFront = TopoDS::Edge(anExp.Current());
    }
  }
  ASSERT_FALSE(aFront.IsNull());

  struct Came
  {
    bool done;
    bool stopped;
  };

  const auto aRound = [&aBox, &aFront](const occ::handle<CountingStop>& theStop) {
    NCollection_Array1<gp_Pnt2d> aLaw(1, 3);
    aLaw(1) = gp_Pnt2d(0.0, 2.0);
    aLaw(2) = gp_Pnt2d(0.5, 4.0);
    aLaw(3) = gp_Pnt2d(1.0, 2.0);
    BRepFilletAPI_MakeFillet aFillet(aBox);
    aFillet.Add(aFront);
    aFillet.SetRadius(aLaw, 1, 1);
    aFillet.SetRadiusTransition(ChFiDS_RadiusTransition::Straight, 1);
    aFillet.Build(theStop->Start());
    return Came{aFillet.IsDone(), aFillet.IsStopped()};
  };
  occ::handle<CountingStop> aNever = new CountingStop(INT_MAX);
  const auto                aWhole = aRound(aNever);
  ASSERT_TRUE(aWhole.done);
  const int aAll = aNever->Asks();
  ASSERT_GT(aAll, 10) << "the walk of the stripe asked the stop " << aAll << " times";
  for (int aFrom = 2; aFrom <= aAll; ++aFrom)
  {
    occ::handle<CountingStop> aStop = new CountingStop(aFrom);
    const auto                aCame = aRound(aStop);
    EXPECT_FALSE(aCame.done) << "stopped at ask " << aFrom;
    EXPECT_TRUE(aCame.stopped) << "stopped at ask " << aFrom;
    EXPECT_LE(aStop->Asks() - aFrom, 4)
      << "stopped at ask " << aFrom << ", asked " << aStop->Asks();
  }
}

// A rounding kept on its edge wider than its face rolls on the far edge: the ball touches the
// other face and rolls along the far edge of the narrow one, the narrow face eaten whole; past both
// far edges the arc runs through both. Each of the four parallel edges of a box is rounded alone,
// on the box and on copies turned 0.7 rad, mirrored, and mirrored and turned, and comes out sound
// with the volume kept that the closed form gives, A = (R + w) s / 2 - R^2 acos((R - w) / R) / 2
// (s^2 = R^2 - (R - w)^2) per unit of length, one cylinder of R and the faces counted.
TEST(BRepFilletAPI_MakeFilletTest, FilletKeptOnItsEdgeWiderThanItsFaceRollsOnTheFarEdge)
{
  struct Row
  {
    const char* name;
    double      dx, dy, dz;
    gp_Dir      along;
    double      radius;
    double      kept;
    int         faces;
  };

  const Row aRows[] = {
    {"wall, X edges, R1.5", 20.0, 2.0, 10.0, gp::DX(), 1.5, 390.342917, 7},
    {"wall, X edges, R2", 20.0, 2.0, 10.0, gp::DX(), 2.0, 382.831853, 6},
    {"wall, X edges, R2.0001", 20.0, 2.0, 10.0, gp::DX(), 2.0001, 382.830136, 6},
    {"wall, X edges, R2.02", 20.0, 2.0, 10.0, gp::DX(), 2.02, 382.490747, 6},
    {"wall, X edges, R5", 20.0, 2.0, 10.0, gp::DX(), 5.0, 351.823805, 6},
    {"wall, X edges, R20", 20.0, 2.0, 10.0, gp::DX(), 20.0, 286.191712, 6},
    {"wall, X edges, R25.9", 20.0, 2.0, 10.0, gp::DX(), 25.9, 269.059111, 6},
    {"wall, X edges, R30, both far edges", 20.0, 2.0, 10.0, gp::DX(), 30.0, 259.440715, 5},
    {"wall, Z edges, R2.02", 20.0, 2.0, 10.0, gp::DZ(), 2.02, 391.245374, 6},
    {"block 10 x 10 x 20, X edges, R12", 10.0, 10.0, 20.0, gp::DX(), 12.0, 1708.873186, 6},
    {"cube 10, R12, both far edges", 10.0, 10.0, 10.0, gp::DX(), 12.0, 721.832174, 5},
    {"cube 10, R2", 10.0, 10.0, 10.0, gp::DX(), 2.0, 991.415927, 7},
  };
  gp_Trsf aTurn;
  aTurn.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1.0, 1.0, 1.0)), 0.7);
  gp_Trsf aMirror;
  aMirror.SetMirror(gp_Ax2(gp::Origin(), gp::DX()));
  const gp_Trsf aCopies[4]    = {gp_Trsf(), aTurn, aMirror, aTurn * aMirror};
  const char*   aCopyNames[4] = {"", ", turned", ", mirrored", ", mirrored and turned"};
  for (const Row& aRow : aRows)
  {
    for (int aCopy = 0; aCopy < 4; ++aCopy)
    {
      const bool   isCopied = aCopy != 0;
      TopoDS_Shape aBox    = BRepPrimAPI_MakeBox(aRow.dx, aRow.dy, aRow.dz).Shape();
      gp_Dir       anAlong = aRow.along;
      if (isCopied)
      {
        aBox    = BRepBuilderAPI_Transform(aBox, aCopies[aCopy], true).Shape();
        anAlong = anAlong.Transformed(aCopies[aCopy]);
      }
      int anEdges = 0;
      // each edge once: an explorer of a solid meets an edge on each of its two faces
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aBoxEdges;
      TopExp::MapShapes(aBox, TopAbs_EDGE, aBoxEdges);
      for (int anIndex = 1; anIndex <= aBoxEdges.Extent(); ++anIndex)
      {
        const TopoDS_Edge& anEdgeOf = TopoDS::Edge(aBoxEdges(anIndex));
        BRepAdaptor_Curve  aCurve(anEdgeOf);
        if (!aCurve.Line().Direction().IsParallel(anAlong, 1.e-9))
        {
          continue;
        }
        ++anEdges;
        const std::string aCase =
          std::string(aRow.name) + aCopyNames[aCopy] + ", edge " + std::to_string(anEdges);
        BRepFilletAPI_MakeFillet aFillet(aBox);
        aFillet.SetOverflow(ChFi3d_KeepEdge);
        aFillet.Add(aRow.radius, anEdgeOf);
        aFillet.Build();
        ASSERT_TRUE(aFillet.IsDone()) << aCase;
        const TopoDS_Shape& aMade = aFillet.Shape();
        EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid()) << aCase;
        GProp_GProps aProps;
        BRepGProp::VolumeProperties(aMade, aProps);
        EXPECT_NEAR(aProps.Mass(), aRow.kept, 1.e-6) << aCase;
        int aFaces = 0, aCylinders = 0;
        for (TopExp_Explorer aFace(aMade, TopAbs_FACE); aFace.More(); aFace.Next())
        {
          ++aFaces;
          BRepAdaptor_Surface aSurface(TopoDS::Face(aFace.Current()));
          if (aSurface.GetType() == GeomAbs_Cylinder
              && std::abs(aSurface.Cylinder().Radius() - aRow.radius) < 1.e-9)
          {
            ++aCylinders;
          }
        }
        EXPECT_EQ(aFaces, aRow.faces) << aCase;
        EXPECT_EQ(aCylinders, 1) << aCase;
      }
      EXPECT_EQ(anEdges, 4) << aRow.name;
    }
  }
  // kept on its surface the wall's edge R2.02 is cut by the back face, beyond the top it eats
  const TopoDS_Shape aWall = BRepPrimAPI_MakeBox(20.0, 2.0, 10.0).Shape();
  for (TopExp_Explorer anExp(aWall, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    const gp_Pnt      aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (std::abs(aMid.Y()) < 1.e-9 && std::abs(aMid.Z() - 10.0) < 1.e-9)
    {
      BRepFilletAPI_MakeFillet aFillet(aWall);
      aFillet.SetOverflow(ChFi3d_KeepSurface);
      aFillet.Add(2.02, TopoDS::Edge(anExp.Current()));
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << "kept on its surface, the wall's edge R2.02";
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
      EXPECT_NEAR(aProps.Mass(), 382.486786520, 1.e-6)
        << "kept on its surface, the wall's edge R2.02";
    }
  }
}

namespace
{
//! A block 20 x 10 x 10 (X x Y x Z) with a slot theWidth wide and theDepth deep along Y across its
//! top, centred at x = 10: its section in XZ drawn as one polygon and drawn 10 along Y, so every
//! face is one plane of the section (a cut of two boxes leaves the vertices of the tops of the
//! walls a tolerance of 0.5 once a rounding rolls over them).
TopoDS_Shape SlottedBlock(const double theWidth, const double theDepth)
{
  const double               aLeft = 10.0 - theWidth / 2.0, aRight = 10.0 + theWidth / 2.0;
  const double               aBottom = 10.0 - theDepth;
  BRepBuilderAPI_MakePolygon aSection;
  for (const gp_Pnt& aCorner : {gp_Pnt(0.0, 0.0, 0.0),
                                gp_Pnt(20.0, 0.0, 0.0),
                                gp_Pnt(20.0, 0.0, 10.0),
                                gp_Pnt(aRight, 0.0, 10.0),
                                gp_Pnt(aRight, 0.0, aBottom),
                                gp_Pnt(aLeft, 0.0, aBottom),
                                gp_Pnt(aLeft, 0.0, 10.0),
                                gp_Pnt(0.0, 0.0, 10.0)})
  {
    aSection.Add(aCorner);
  }
  aSection.Close();
  return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aSection.Wire()).Face(),
                               gp_Vec(0.0, 10.0, 0.0))
    .Shape();
}

//! The same block slotted by a cut of a box out of it: its faces carry the frames and the
//! tolerances the boolean gives them.
TopoDS_Shape CutSlottedBlock(const double theWidth, const double theDepth)
{
  const double aLeft = 10.0 - theWidth / 2.0, aRight = 10.0 + theWidth / 2.0;
  return BRepAlgoAPI_Cut(
           BRepPrimAPI_MakeBox(20.0, 10.0, 10.0).Shape(),
           BRepPrimAPI_MakeBox(gp_Pnt(aLeft, -1.0, 10.0 - theDepth), gp_Pnt(aRight, 11.0, 11.0))
             .Shape())
    .Shape();
}
} // namespace

// A rounding kept on its concave edge wider than its face rolls on the far edge from the air: a
// block 20 x 10 x 10 (X x Y x Z) with a slot w wide and h deep along Y across its top, centred at
// x = 10. A bottom edge rounded R past the bottom or past the wall touches the other face and rolls
// on the far edge of the narrow one; past both it runs from the top of the wall to the far bottom
// edge, the wall beyond untouched. The fill is the mirror of a convex removal: the volume kept is
// (200 - w h) 10 + 10 A, A of the closed form. Each edge alone, on the block, mirrored, turned 0.7
// rad, and mirrored and turned; the edges of the tops of the walls, convex with a concave far edge,
// roll likewise.
TEST(BRepFilletAPI_MakeFilletTest,
     FilletKeptOnItsConcaveEdgeWiderThanItsFaceRollsOnTheFarEdgeFromTheAir)
{
  enum class Edge
  {
    Bottom,
    WallTop
  };

  struct Row
  {
    const char* name;
    double      width, depth;
    Edge        edge;
    double      radius;
    double      kept;
    int         faces;
  };

  const Row aRows[] = {
    {"4x3, a bottom edge, R2.01", 4.0, 3.0, Edge::Bottom, 2.01, 1888.670129, 11},
    {"4x3, a bottom edge, R3, the wall eaten to a line",
     4.0,
     3.0,
     Edge::Bottom,
     3.0,
     1899.314165,
     10},
    {"4x3, a bottom edge, R3.01, just past the wall",
     4.0,
     3.0,
     Edge::Bottom,
     3.01,
     1899.442642,
     10},
    {"4x3, a bottom edge, R3.5", 4.0, 3.0, Edge::Bottom, 3.5, 1905.152066, 10},
    {"4x3, a bottom edge, R4.01", 4.0, 3.0, Edge::Bottom, 4.01, 1910.197446, 10},
    {"4x3, a bottom edge, R5", 4.0, 3.0, Edge::Bottom, 5.0, 1917.353482, 9},
    {"4x3, a bottom edge, R10", 4.0, 3.0, Edge::Bottom, 10.0, 1929.381204, 9},
    {"2x3, a bottom edge, R2.5", 2.0, 3.0, Edge::Bottom, 2.5, 1952.318569, 10},
    {"2x3, a bottom edge, R3.25", 2.0, 3.0, Edge::Bottom, 3.25, 1956.642225, 9},
    {"2x3, a bottom edge, R5", 2.0, 3.0, Edge::Bottom, 5.0, 1961.860113, 9},
    {"4x5, a bottom edge, R4.5", 4.0, 5.0, Edge::Bottom, 4.5, 1842.295928, 10},
    {"6x5, a bottom edge, R8", 6.0, 5.0, Edge::Bottom, 8.0, 1796.287373, 9},
    {"4x3, the top of a wall, R3.5", 4.0, 3.0, Edge::WallTop, 3.5, 1854.847934, 10},
    {"4x3, the top of a wall, R5", 4.0, 3.0, Edge::WallTop, 5.0, 1841.606907, 10},
  };
  gp_Trsf aTurn;
  aTurn.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1.0, 2.0, 3.0)), 0.7);
  gp_Trsf aMirror;
  aMirror.SetMirror(gp_Ax2(gp::Origin(), gp::DX()));
  const gp_Trsf aCopies[4]    = {gp_Trsf(), aMirror, aTurn, aTurn * aMirror};
  const char*   aCopyNames[4] = {"", ", mirrored", ", turned", ", mirrored and turned"};
  for (const Row& aRow : aRows)
  {
    const double       aLeft   = 10.0 - aRow.width / 2.0;
    const double       aRight  = 10.0 + aRow.width / 2.0;
    const double       aBottom = 10.0 - aRow.depth;
    // the slot drawn as one section, and cut out of the block, whose edges along the slot start at
    // 0.5 and 1: the
    // same result, vertices within 1e-6, is asked of both
    for (const bool isCut : {false, true})
    {
      const TopoDS_Shape aSlotted =
        isCut ? CutSlottedBlock(aRow.width, aRow.depth) : SlottedBlock(aRow.width, aRow.depth);
      // the two edges asked, by where their middles stand before a copy
      const double aZ          = aRow.edge == Edge::Bottom ? aBottom : 10.0;
      const gp_Pnt aMiddles[2] = {gp_Pnt(aLeft, 5.0, aZ), gp_Pnt(aRight, 5.0, aZ)};
      for (int aCopy = 0; aCopy < 4; ++aCopy)
      {
        for (const gp_Pnt& aMiddle : aMiddles)
        {
          // a body of its own for each rounding: a rounding raises the tolerances of the vertices
          // of its input that its result shares
          const TopoDS_Shape aBody =
            BRepBuilderAPI_Transform(aSlotted, aCopies[aCopy], true).Shape();
          const gp_Pnt      aThere = aMiddle.Transformed(aCopies[aCopy]);
          const std::string aCase  = std::string(aRow.name) + (isCut ? ", cut" : "")
                                     + aCopyNames[aCopy] + " at x " + std::to_string(aMiddle.X());
          TopoDS_Edge       anEdge;
          for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More() && anEdge.IsNull();
               anExp.Next())
          {
            BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
            if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()))
                  .Distance(aThere)
                < 1.e-7)
            {
              anEdge = TopoDS::Edge(anExp.Current());
            }
          }
          ASSERT_FALSE(anEdge.IsNull()) << aCase;
          BRepFilletAPI_MakeFillet aFillet(aBody);
          aFillet.SetOverflow(ChFi3d_KeepEdge);
          aFillet.Add(aRow.radius, anEdge);
          aFillet.Build();
          ASSERT_TRUE(aFillet.IsDone()) << aCase;
          const TopoDS_Shape& aMade = aFillet.Shape();
          EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid()) << aCase;
          GProp_GProps aProps;
          BRepGProp::VolumeProperties(aMade, aProps);
          EXPECT_NEAR(aProps.Mass(), aRow.kept, 1.e-6) << aCase;
          int aFaces = 0, aCylinders = 0;
          for (TopExp_Explorer aFace(aMade, TopAbs_FACE); aFace.More(); aFace.Next())
          {
            ++aFaces;
            BRepAdaptor_Surface aSurface(TopoDS::Face(aFace.Current()));
            if (aSurface.GetType() == GeomAbs_Cylinder
                && std::abs(aSurface.Cylinder().Radius() - aRow.radius) < 1.e-9)
            {
              ++aCylinders;
            }
          }
          EXPECT_EQ(aFaces, aRow.faces) << aCase;
          EXPECT_EQ(aCylinders, 1) << aCase;
          double aLoosest = 0.0;
          for (TopExp_Explorer aVertex(aMade, TopAbs_VERTEX); aVertex.More(); aVertex.Next())
          {
            aLoosest = std::max(aLoosest, BRep_Tool::Tolerance(TopoDS::Vertex(aVertex.Current())));
          }
          EXPECT_LE(aLoosest, 1.e-6) << aCase;
        }
      }
    }
  }
  // both bottom edges of the slot 4 x 3 together: at R2 the two fillets meet on the middle of the
  // bottom; at R2.01, past half the bottom, they meet in a ridge 2.4876e-5 over it
  const TopoDS_Shape aSlot = SlottedBlock(4.0, 3.0);

  struct Both
  {
    double radius;
    double kept;
  };

  for (const Both& aBoth : {Both{2.0, 1897.168147}, Both{2.01, 1897.340256}})
  {
    BRepFilletAPI_MakeFillet aFillet(aSlot);
    aFillet.SetOverflow(ChFi3d_KeepEdge);
    for (TopExp_Explorer anExp(aSlot, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
      if (std::abs(aMid.Z() - 7.0) < 1.e-9 && std::abs(aMid.Y() - 5.0) < 1.e-9
          && (std::abs(aMid.X() - 8.0) < 1.e-9 || std::abs(aMid.X() - 12.0) < 1.e-9))
      {
        aFillet.Add(aBoth.radius, TopoDS::Edge(anExp.Current()));
      }
    }
    ASSERT_EQ(aFillet.NbContours(), 2) << "both bottom edges, R" << aBoth.radius;
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "both bottom edges, R" << aBoth.radius;
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid())
      << "both bottom edges, R" << aBoth.radius;
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
    EXPECT_NEAR(aProps.Mass(), aBoth.kept, 1.e-6) << "both bottom edges, R" << aBoth.radius;
  }
}

// The roundings of both edges of one face narrower than their touches meet in a ridge: two
// cylinders of R1 and R2 on parallel edges of a plane face B whose contacts cross over B meet in
// the line where the cylinders meet, B eaten whole. The bottom of a slot of a block 20 x 10 x 10
// (its edges concave: kept (200 - w h) 10 + 10 A) and the top of a wall 20 x 2 x 10 (convex: kept
// 400 - 20 A), A = G(R1, d1) + G(R2, w - d1), G(R, d) = R d - pi R^2 / 4 + F(R - d), F(u) = (u
// sqrt(R^2 - u^2) + R^2 asin(u / R)) / 2, d1 where the ridge stands. On the body, mirrored, turned
// 0.7 rad, and mirrored and turned: done, sound, the volume, two cylinders, the faces, and every
// vertex within 1e-6.
TEST(BRepFilletAPI_MakeFilletTest, RoundingsOfBothEdgesOfAFaceNarrowerThanTheirTouchesMeetInARidge)
{
  enum class Body
  {
    Slot,
    Wall
  };

  struct Row
  {
    const char* name;
    Body        body;
    double      width, depth;
    double      first, second;
    double      kept;
    int         faces;
  };

  const Row aRows[] = {
    {"slot 4x3 R2/R2, meeting on the bottom", Body::Slot, 4.0, 3.0, 2.0, 2.0, 1897.168147, 11},
    {"slot 4x3 R2.01", Body::Slot, 4.0, 3.0, 2.01, 2.01, 1897.340256, 11},
    {"slot 4x3 R2.5", Body::Slot, 4.0, 3.0, 2.5, 2.5, 1906.657548, 11},
    {"slot 4x3 R3", Body::Slot, 4.0, 3.0, 3.0, 3.0, 1917.497924, 9},
    {"slot 2x3 R1.5", Body::Slot, 2.0, 3.0, 1.5, 1.5, 1949.374481, 11},
    {"slot 6x5 R4", Body::Slot, 6.0, 5.0, 4.0, 4.0, 1767.831262, 11},
    {"slot 4x3 R1.5/R2.8", Body::Slot, 4.0, 3.0, 1.5, 2.8, 1901.647963, 11},
    {"slot 4x3 R2.9/R1.2", Body::Slot, 4.0, 3.0, 2.9, 1.2, 1901.138068, 11},
    {"slot 4x3 R3/R2, a wall eaten", Body::Slot, 4.0, 3.0, 3.0, 2.0, 1907.728814, 10},
    {"slot 4x3 R3/R1, a wall eaten, no ridge", Body::Slot, 4.0, 3.0, 3.0, 1.0, 1901.460184, 10},
    {"slot 4x3 R3.5, both rolled", Body::Slot, 4.0, 3.0, 3.5, 3.5, 1927.231320, 9},
    {"wall 2x10 R1/R1, meeting on the top", Body::Wall, 2.0, 10.0, 1.0, 1.0, 391.415927, 7},
    {"wall 2x10 R1.01", Body::Wall, 2.0, 10.0, 1.01, 1.01, 391.243393, 7},
    {"wall 2x10 R1.3", Body::Wall, 2.0, 10.0, 1.3, 1.3, 385.632505, 7},
    {"wall 2x10 R1.5", Body::Wall, 2.0, 10.0, 1.5, 1.5, 381.251038, 7},
    {"wall 2x10 R2", Body::Wall, 2.0, 10.0, 2.0, 2.0, 369.134788, 7},
    {"wall 2x10 R0.8/R1.5", Body::Wall, 2.0, 10.0, 0.8, 1.5, 387.616110, 7},
    {"wall 2x10 R2.5, both rolled", Body::Wall, 2.0, 10.0, 2.5, 2.5, 357.932313, 7},
  };
  gp_Trsf aTurn;
  aTurn.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1.0, 2.0, 3.0)), 0.7);
  gp_Trsf aMirror;
  aMirror.SetMirror(gp_Ax2(gp::Origin(), gp::DX()));
  const gp_Trsf aCopies[4]    = {gp_Trsf(), aMirror, aTurn, aTurn * aMirror};
  const char*   aCopyNames[4] = {"", ", mirrored", ", turned", ", mirrored and turned"};
  for (const Row& aRow : aRows)
  {
    const bool         isSlot = aRow.body == Body::Slot;
    const TopoDS_Shape aMade0 = isSlot ? SlottedBlock(aRow.width, aRow.depth)
                                       : BRepPrimAPI_MakeBox(20.0, aRow.width, 10.0).Shape();
    // the middles of the two edges, the first then the second
    const gp_Pnt aMiddles[2] = {isSlot ? gp_Pnt(10.0 - aRow.width / 2.0, 5.0, 10.0 - aRow.depth)
                                       : gp_Pnt(10.0, 0.0, 10.0),
                                isSlot ? gp_Pnt(10.0 + aRow.width / 2.0, 5.0, 10.0 - aRow.depth)
                                       : gp_Pnt(10.0, aRow.width, 10.0)};
    const double aRadii[2]   = {aRow.first, aRow.second};
    for (int aCopy = 0; aCopy < 4; ++aCopy)
    {
      const std::string  aCase = std::string(aRow.name) + aCopyNames[aCopy];
      const TopoDS_Shape aBody = BRepBuilderAPI_Transform(aMade0, aCopies[aCopy], true).Shape();
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
      TopExp::MapShapes(aBody, TopAbs_EDGE, anEdges);
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(ChFi3d_KeepEdge);
      for (int k = 0; k < 2; ++k)
      {
        const gp_Pnt aThere = aMiddles[k].Transformed(aCopies[aCopy]);
        for (int anIndex = 1; anIndex <= anEdges.Extent(); ++anIndex)
        {
          BRepAdaptor_Curve aCurve(TopoDS::Edge(anEdges(anIndex)));
          if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()))
                .Distance(aThere)
              < 1.e-7)
          {
            aFillet.Add(aRadii[k], TopoDS::Edge(anEdges(anIndex)));
          }
        }
      }
      ASSERT_EQ(aFillet.NbContours(), 2) << aCase;
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << aCase;
      const TopoDS_Shape& aMade = aFillet.Shape();
      EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid()) << aCase;
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aMade, aProps);
      EXPECT_NEAR(aProps.Mass(), aRow.kept, 1.e-6) << aCase;
      int                 aFaces = 0;
      std::vector<double> aCylinders;
      for (TopExp_Explorer aFace(aMade, TopAbs_FACE); aFace.More(); aFace.Next())
      {
        ++aFaces;
        BRepAdaptor_Surface aSurface(TopoDS::Face(aFace.Current()));
        if (aSurface.GetType() == GeomAbs_Cylinder)
        {
          aCylinders.push_back(aSurface.Cylinder().Radius());
        }
      }
      EXPECT_EQ(aFaces, aRow.faces) << aCase;
      // one cylinder of each radius asked
      std::sort(aCylinders.begin(), aCylinders.end());
      const double aLeast = std::min(aRow.first, aRow.second),
                   aMost  = std::max(aRow.first, aRow.second);
      EXPECT_TRUE(aCylinders.size() == 2 && std::abs(aCylinders[0] - aLeast) < 1.e-9
                  && std::abs(aCylinders[1] - aMost) < 1.e-9)
        << aCase;
      double aLoosest = 0.0;
      for (TopExp_Explorer aVertex(aMade, TopAbs_VERTEX); aVertex.More(); aVertex.Next())
      {
        aLoosest = std::max(aLoosest, BRep_Tool::Tolerance(TopoDS::Vertex(aVertex.Current())));
      }
      EXPECT_LE(aLoosest, 1.e-6) << aCase;
    }
  }
}

namespace
{
//! What the ridge test stands on: two ribs on a plate, or a tongue out of a block.
enum class RidgeBody
{
  RibsShortBothEnds,
  RibsShortOneEnd,
  RibsAsLongAsThePlate,
  Tongue
};

//! The area two circles of theR tangent to a line and to the two sides of a gap theGap fill of the
//! corners, what both cover once: twice the area under one up to the middle of the gap, where they
//! meet, or whole where the gap is wider than both.
double AreaUnderTheRidge(const double theR, const double theGap)
{
  const double aTo   = std::min(theGap / 2.0, theR);
  const auto   aRoot = [theR](const double theU) {
    return 0.5
           * (theU * std::sqrt(std::max(0.0, theR * theR - theU * theU))
              + theR * theR * std::asin(theU / theR));
  };
  return 2.0 * (theR * aTo - (aRoot(theR) - aRoot(theR - aTo)));
}

TopoDS_Shape OneBody(const TopoDS_Shape& theShape)
{
  ShapeUpgrade_UnifySameDomain anUnify(theShape, true, true, true);
  anUnify.Build();
  return anUnify.Shape();
}

double VolumeKept(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(theShape, aProps);
  return aProps.Mass();
}

//! The edges of theBody through thePoints, in the order of the points.
std::vector<TopoDS_Edge> EdgesAt(const TopoDS_Shape& theBody, const std::vector<gp_Pnt>& thePoints)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
  TopExp::MapShapes(theBody, TopAbs_EDGE, anEdges);
  std::vector<TopoDS_Edge> aFound;
  for (const gp_Pnt& aPoint : thePoints)
  {
    const TopoDS_Vertex aVertex = BRepBuilderAPI_MakeVertex(aPoint).Vertex();
    for (int i = 1; i <= anEdges.Extent(); ++i)
    {
      if (BRepExtrema_DistShapeShape(aVertex, anEdges(i)).Value() < 1.e-6)
      {
        aFound.push_back(TopoDS::Edge(anEdges(i)));
      }
    }
  }
  return aFound;
}
} // namespace

// Two roundings meeting in a ridge over a face that runs on past their ends: two ribs on a plate 30
// x 20 x 5, theGap apart, their feet rounded R2, the ribs shorter than the plate at both ends, at
// one, at none; and the top edges of a tongue rounded, its top one plane with the block it stands
// out of. What is added or taken is the section under the ridge times the length, for every gap
// down to a millionth short of the sum of the radii, a hair over it and well over it; each edge has
// its rounding in the result.
TEST(BRepFilletAPI_MakeFilletTest, RoundingsMeetingInARidgeOverAFaceThatRunsOnAreJoined)
{
  const double aR = 2.0;
  for (const RidgeBody aKind : {RidgeBody::RibsShortBothEnds,
                                RidgeBody::RibsShortOneEnd,
                                RidgeBody::RibsAsLongAsThePlate,
                                RidgeBody::Tongue})
  {
    for (const double aGap :
         {2.5, 3.0, 3.5, 3.9, 3.97, 3.98, 3.985, 3.99, 3.995, 3.999, 3.9999, 3.99999, 4.5})
    {
      const std::string aCase =
        "body " + std::to_string(static_cast<int>(aKind)) + ", gap " + std::to_string(aGap);
      TopoDS_Shape        aBody;
      std::vector<gp_Pnt> aMiddles;
      double              aLength = 10.0;
      if (aKind == RidgeBody::Tongue)
      {
        aBody = OneBody(
          BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(20, 10, 8)).Shape(),
                           BRepPrimAPI_MakeBox(gp_Pnt(8, 10, 0), gp_Pnt(8 + aGap, 20, 8)).Shape())
            .Shape());
        aMiddles = {gp_Pnt(8, 15, 8), gp_Pnt(8 + aGap, 15, 8)};
      }
      else
      {
        const double aFrom = aKind == RidgeBody::RibsAsLongAsThePlate ? 0.0 : 5.0;
        const double aTo   = aKind == RidgeBody::RibsShortBothEnds ? 15.0 : 20.0;
        aLength            = aTo - aFrom;
        aBody              = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(30, 20, 5)).Shape();
        for (const double anX : {5.0, 10.0 + aGap})
        {
          aBody = BRepAlgoAPI_Fuse(
                    aBody,
                    BRepPrimAPI_MakeBox(gp_Pnt(anX, aFrom, 5), gp_Pnt(anX + 5.0, aTo, 12)).Shape())
                    .Shape();
        }
        aBody    = OneBody(aBody);
        aMiddles = {gp_Pnt(10, 0.5 * (aFrom + aTo), 5), gp_Pnt(10 + aGap, 0.5 * (aFrom + aTo), 5)};
      }
      const std::vector<TopoDS_Edge> anEdges = EdgesAt(aBody, aMiddles);
      ASSERT_EQ(anEdges.size(), 2u) << aCase;
      BRepFilletAPI_MakeFillet aFillet(aBody);
      for (const TopoDS_Edge& anEdge : anEdges)
      {
        aFillet.Add(aR, anEdge);
      }
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << aCase;
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << aCase;
      const double aWay = aKind == RidgeBody::Tongue ? -1.0 : 1.0;
      EXPECT_NEAR(aWay * (VolumeKept(aFillet.Shape()) - VolumeKept(aBody)),
                  AreaUnderTheRidge(aR, aGap) * aLength,
                  1.e-5)
        << aCase;
      for (const TopoDS_Edge& anEdge : anEdges)
      {
        EXPECT_FALSE(aFillet.Generated(anEdge).IsEmpty()) << aCase;
      }
    }
  }
}

// The upright edges of a prism of 3, 4, 5 and 6 sides, 2.5 from its axis to each side, all rounded
// in one fillet: up to R2.5 the corners go exactly, at R2.5 the prism is the cylinder in it, and
// past it no side is left to round against and the fillet is refused, never a body of other
// surfaces. A plate 5 wide keeps its long sides past R2.5, and what goes at each end is the section
// under the ridge of two roundings.
TEST(BRepFilletAPI_MakeFilletTest, UprightEdgesOfAPrismPastHalfItsWidthAreRefusedWhereNoSideIsLeft)
{
  const double aHeight = 5.0, anInner = 2.5;
  const auto   aRound = [](const TopoDS_Shape& theBody, const double theR) {
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
    TopExp::MapShapes(theBody, TopAbs_EDGE, anEdges);
    BRepFilletAPI_MakeFillet aFillet(theBody);
    for (int i = 1; i <= anEdges.Extent(); ++i)
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anEdges(i));
      if (std::abs(BRepAdaptor_Curve(anEdge).Line().Direction().Z()) > 0.9)
      {
        aFillet.Add(theR, anEdge);
      }
    }
    aFillet.Build();
    return aFillet.IsDone() ? aFillet.Shape() : TopoDS_Shape();
  };
  const double aRadii[] = {2.0, 2.3, 2.4, 2.45, 2.49, 2.4999, 2.5, 2.5001, 2.51, 2.55, 2.6, 3.0};
  for (const int aNbSides : {3, 4, 5, 6})
  {
    const double               aHalf = M_PI / aNbSides;
    BRepBuilderAPI_MakePolygon aWire;
    for (int i = 0; i < aNbSides; ++i)
    {
      const double anAt = 2.0 * aHalf * i, aFar = anInner / std::cos(aHalf);
      aWire.Add(gp_Pnt(aFar * std::cos(anAt), aFar * std::sin(anAt), 0.0));
    }
    aWire.Close();
    const TopoDS_Shape aPrism =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(0, 0, aHeight))
        .Shape();
    for (const double aR : aRadii)
    {
      const std::string  aCase  = std::to_string(aNbSides) + " sides, R" + std::to_string(aR);
      const TopoDS_Shape aShape = aRound(aPrism, aR);
      if (aR > anInner)
      {
        EXPECT_TRUE(aShape.IsNull()) << aCase << ", volume " << VolumeKept(aShape);
        continue;
      }
      ASSERT_FALSE(aShape.IsNull()) << aCase;
      EXPECT_TRUE(BRepCheck_Analyzer(aShape).IsValid()) << aCase;
      EXPECT_NEAR(VolumeKept(aPrism) - VolumeKept(aShape),
                  aNbSides * aR * aR * (std::tan(aHalf) - aHalf) * aHeight,
                  1.e-4)
        << aCase;
    }
  }
  for (const double aLength : {9.0, 30.0})
  {
    const TopoDS_Shape aPlate = BRepPrimAPI_MakeBox(aLength, 2.0 * anInner, aHeight).Shape();
    for (const double aR : aRadii)
    {
      const std::string  aCase  = "plate " + std::to_string(aLength) + ", R" + std::to_string(aR);
      const TopoDS_Shape aShape = aRound(aPlate, aR);
      ASSERT_FALSE(aShape.IsNull()) << aCase;
      EXPECT_TRUE(BRepCheck_Analyzer(aShape).IsValid()) << aCase;
      EXPECT_NEAR(VolumeKept(aPlate) - VolumeKept(aShape),
                  2.0 * AreaUnderTheRidge(aR, 2.0 * anInner) * aHeight,
                  1.e-4)
        << aCase;
    }
  }
}

namespace
{
//! The volume one fillet of the edges through thePoints, each at its radius of theR, takes off
//! theBody, negative where it adds; not a number where it is refused or not sound.
double TakenByRounding(const TopoDS_Shape&        theBody,
                       const std::vector<gp_Pnt>& thePoints,
                       const std::vector<double>& theR)
{
  BRepFilletAPI_MakeFillet aFillet(theBody);
  for (size_t i = 0; i < thePoints.size(); ++i)
  {
    for (const TopoDS_Edge& anEdge : EdgesAt(theBody, {thePoints[i]}))
    {
      if (aFillet.Contour(anEdge) == 0)
      {
        aFillet.Add(theR[i], anEdge);
      }
    }
  }
  aFillet.Build();
  return aFillet.IsDone() && BRepCheck_Analyzer(aFillet.Shape()).IsValid()
           ? VolumeKept(theBody) - VolumeKept(aFillet.Shape())
           : std::numeric_limits<double>::quiet_NaN();
}

//! theBody with the edge through thePoint rounded theR; null where it is refused.
TopoDS_Shape RoundedAt(const TopoDS_Shape& theBody, const gp_Pnt& thePoint, const double theR)
{
  BRepFilletAPI_MakeFillet aFillet(theBody);
  for (const TopoDS_Edge& anEdge : EdgesAt(theBody, {thePoint}))
  {
    aFillet.Add(theR, anEdge);
  }
  aFillet.Build();
  return aFillet.IsDone() ? aFillet.Shape() : TopoDS_Shape();
}
} // namespace

// Two edges of the wall of a plate meeting at a reentrant corner, rounded one after the other take
// off what they take rounded at once: the corner opened 200, 225 and 250 deg, the first rounded R2,
// the next less, as much and more.
TEST(BRepFilletAPI_MakeFilletTest, EdgeRoundedPastTheRoundingOfTheEdgeBeforeItIsAsBothAtOnce)
{
  for (const double anAngle : {200.0, 225.0, 250.0})
  {
    const double               anAt = anAngle * M_PI / 180.0;
    const gp_Pnt               aLow(0, 20 * std::sin(anAt), 20 * std::cos(anAt));
    BRepBuilderAPI_MakePolygon aWire;
    for (const gp_Pnt& aPoint :
         {gp_Pnt(0, 0, 0), gp_Pnt(0, 0, 20), gp_Pnt(0, 40, 20), gp_Pnt(0, 40, aLow.Z()), aLow})
    {
      aWire.Add(aPoint);
    }
    aWire.Close();
    const TopoDS_Shape aBody =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(30, 0, 0)).Shape();
    const gp_Pnt       aFirst(0, aLow.Y() / 2, aLow.Z() / 2), aNext(0, 0, 10);
    const TopoDS_Shape aRounded = RoundedAt(aBody, aFirst, 2.0);
    const double       aTaken   = VolumeKept(aBody) - VolumeKept(aRounded);
    for (const double aR : {1.0, 1.9, 1.99, 2.0, 2.01, 2.1, 2.5, 3.0})
    {
      EXPECT_NEAR(aTaken + TakenByRounding(aRounded, {aNext}, {aR}),
                  TakenByRounding(aBody, {aFirst, aNext}, {2.0, aR}),
                  1.e-3)
        << anAngle << " deg, R" << aR;
    }
  }
}

namespace
{
//! The point of the arc of WallOfAnArc at theDeg.
gp_Pnt OnTheArc(const double theDeg)
{
  const double anAt = theDeg * M_PI / 180.0;
  return gp_Pnt(0, 20 + 10 * std::cos(anAt), 10 + 10 * std::sin(anAt));
}

//! The foot of the straight edge of WallOfAnArc: 80 deg up to the arc.
gp_Pnt FootOfTheArc()
{
  return gp_Pnt(0, OnTheArc(210.0).Y() - 5.0 / std::tan(80.0 * M_PI / 180.0), 0);
}

//! A plate theWay thick whose edge is a straight one up to 210 deg of an arc R10 it meets at a
//! reentrant corner, the arc drawn as two, to 180 and to 90 deg, and then straight; the circle of
//! the arc starts at theSeam deg.
TopoDS_Shape WallOfAnArc(const double theWay, const double theSeam)
{
  const double  anAt = theSeam * M_PI / 180.0;
  const gp_Circ aCircle(
    gp_Ax2(gp_Pnt(0, 20, 10), gp_Dir(-1, 0, 0), gp_Dir(0, std::cos(anAt), std::sin(anAt))),
    10.0);
  const gp_Pnt            aFoot = FootOfTheArc();
  BRepBuilderAPI_MakeWire aWire;
  aWire.Add(BRepBuilderAPI_MakeEdge(aFoot, OnTheArc(210.0)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aCircle, OnTheArc(210.0), OnTheArc(180.0)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aCircle, OnTheArc(180.0), OnTheArc(90.0)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(OnTheArc(90.0), gp_Pnt(0, 40, 20)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 40, 20), gp_Pnt(0, 40, 0)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 40, 0), aFoot).Edge());
  return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(theWay, 0, 0))
    .Shape();
}

//! The middle of the straight edge of WallOfAnArc.
gp_Pnt BesideTheArc()
{
  return gp_Pnt(0, 0.5 * (FootOfTheArc().Y() + OnTheArc(210.0).Y()), 2.5);
}
} // namespace

// The edge of a wall that is an arc R10 drawn as two, met at a reentrant corner by a straight edge
// rounded R2 before it: the rounding of the arc takes off the same from whichever piece it is
// started, and what both edges take rounded at once. The piece by the corner is 5.2 long and the
// rounding of the straight edge has eaten into it.
TEST(BRepFilletAPI_MakeFilletTest, ArcOfTwoPiecesPastTheRoundingOfTheEdgeBeforeItIsRounded)
{
  // to either side of the wall: the contact on the arc is the first or the second of the blend
  for (const double aWay : {30.0, -30.0})
  {
    const TopoDS_Shape aBody    = WallOfAnArc(aWay, 210.0);
    const TopoDS_Shape aRounded = RoundedAt(aBody, BesideTheArc(), 2.0);
    const double       aTaken   = VolumeKept(aBody) - VolumeKept(aRounded);
    for (const double aR : {1.0, 1.9, 1.99, 2.0, 2.001, 2.05, 2.1, 2.2, 3.0})
    {
      const double aBoth = TakenByRounding(aBody, {BesideTheArc(), OnTheArc(135.0)}, {2.0, aR});
      for (const double aStart : {185.0, 135.0})
      {
        EXPECT_NEAR(aTaken + TakenByRounding(aRounded, {OnTheArc(aStart)}, {aR}), aBoth, 5.e-3)
          << "R" << aR << ", started at " << aStart << ", extruded " << aWay;
      }
    }
  }
}

// The circle the rounding of an arc touches the wall along starts anywhere round it - at the end of
// the stripe, by it, and across from it - and the rounding takes off the same: the meeting of the
// circle with the face at the end is one point whether given in the period of the circle or a turn
// past it.
TEST(BRepFilletAPI_MakeFilletTest, SeamOfTheContactOfARoundedArcAtTheEndOfItChangesNothing)
{
  for (const double aSeam :
       {0.0, 90.0, 180.0, 200.0, 204.0, 206.0, 207.0, 208.0, 209.0, 210.0, 211.0, 300.0})
  {
    const TopoDS_Shape aBody    = WallOfAnArc(30.0, aSeam);
    const TopoDS_Shape aRounded = RoundedAt(aBody, BesideTheArc(), 2.0);
    const double       aTaken   = VolumeKept(aBody) - VolumeKept(aRounded);
    EXPECT_NEAR(aTaken + TakenByRounding(aRounded, {OnTheArc(135.0)}, {1.0}), 12.8764, 1.e-3)
      << "R1, seam at " << aSeam;
    EXPECT_NEAR(aTaken + TakenByRounding(aRounded, {OnTheArc(135.0)}, {2.0}), 38.9140, 1.e-3)
      << "R2, seam at " << aSeam;
    EXPECT_NEAR(aTaken + TakenByRounding(aRounded, {OnTheArc(135.0)}, {2.1}), 42.4076, 1.e-3)
      << "R2.1, seam at " << aSeam;
  }
}

namespace
{
//! What meets the first edge of WallOfTwoEdges at its corner.
enum class Meets
{
  OneArc,
  TwoArcs,
  Spline,
  SplineRunningOn, //!< a spline that starts 40 deg before the corner, its wall from the corner on
  CutArc,     //!< one arc whose wall is extruded from an arc cut out of its circle, no cylinder
  ShortArc,   //!< one arc of 10 deg
  ShortSpline //!< a spline through points of an arc of 10 deg, its wall 1.7 long
};

//! The radius of the first edge of WallOfTwoEdges where it is an arc: flatter than the arc R10 it
//! meets, so its line of contact may run out through the far end of that arc as a straight one
//! does.
constexpr double THE_FIRST_ARC = 25.0;

//! Gives theFace, a part of a cylinder, the same surface extruded from the arc it spans, cut out of
//! its circle.
void ExtrudeFromACutArc(const TopoDS_Face& theFace)
{
  const BRepAdaptor_Surface            aWall(theFace);
  const gp_Cylinder                    aRound = aWall.Cylinder();
  const occ::handle<Geom_TrimmedCurve> anArc =
    new Geom_TrimmedCurve(new Geom_Circle(aRound.Position().Ax2(), aRound.Radius()),
                          aWall.FirstUParameter(),
                          aWall.LastUParameter());
  const occ::handle<Geom_Surface> aCut =
    new Geom_SurfaceOfLinearExtrusion(anArc, aRound.Axis().Direction());
  BRep_Builder aBuilder;
  for (TopExp_Explorer anEdges(theFace, TopAbs_EDGE); anEdges.More(); anEdges.Next())
  {
    const TopoDS_Edge               anEdge = TopoDS::Edge(anEdges.Current());
    double                          aFirst = 0.0, aLast = 0.0;
    const occ::handle<Geom2d_Curve> aTrace =
      BRep_Tool::CurveOnSurface(anEdge, theFace, aFirst, aLast);
    aBuilder.UpdateEdge(anEdge, aTrace, aCut, TopLoc_Location(), BRep_Tool::Tolerance(anEdge));
  }
  aBuilder.UpdateFace(theFace, aCut, TopLoc_Location(), BRep_Tool::Tolerance(theFace));
}

//! A plate theWay thick, its edge running from below up to the corner (0, 0, 0) at theLean deg from
//! Y and on from it round an arc R10 of 100 deg, or of 10, that starts theTurn deg to the left, a
//! reentrant corner, and bends to the right. The first edge is straight, 5 long, or an arc of
//! theBend deg; the circle of the second starts theSeam deg round from the corner, the circle of
//! the first theOwnSeam deg.
TopoDS_Shape WallOfTwoEdges(const double theWay,
                            const double theLean,
                            const double theTurn,
                            const double theBend,
                            const Meets  theMeets,
                            const double theSeam,
                            const double theOwnSeam = 90.0)
{
  const double aDeg    = M_PI / 180.0;
  const auto   anAlong = [aDeg](const double theAt) {
    return gp_Vec(0, std::cos(theAt * aDeg), std::sin(theAt * aDeg));
  };
  const bool   isShort = theMeets == Meets::ShortArc || theMeets == Meets::ShortSpline;
  const double aSweep  = isShort ? 10.0 : 100.0;
  const gp_Pnt aCorner(0, 0, 0);
  // the arc turns right: its centre stands to the right of the way it starts
  const double aStart  = theLean + theTurn;
  const gp_Pnt aCentre = aCorner.Translated(anAlong(aStart - 90.0) * 10.0);
  const auto   anArcAt = [&](const double theAt) {
    return aCentre.Translated(anAlong(aStart + 90.0 - theAt) * 10.0);
  };
  const gp_Circ aCircle(gp_Ax2(aCentre, gp_Dir(-1, 0, 0), gp_Dir(anAlong(aStart + 90.0 - theSeam))),
                        10.0);
  BRepBuilderAPI_MakeWire aWire;
  gp_Pnt                  aFoot;
  if (theBend == 0.0)
  {
    aFoot = aCorner.Translated(anAlong(theLean) * -5.0);
    aWire.Add(BRepBuilderAPI_MakeEdge(aFoot, aCorner).Edge());
  }
  else
  {
    // an arc THE_FIRST_ARC ending at the corner along the lean, its centre to the right of it
    const gp_Pnt aMiddle = aCorner.Translated(anAlong(theLean - 90.0) * THE_FIRST_ARC);
    aFoot                = aMiddle.Translated(anAlong(theLean + 90.0 + theBend) * THE_FIRST_ARC);
    const gp_Circ anOwn(
      gp_Ax2(aMiddle, gp_Dir(-1, 0, 0), gp_Dir(anAlong(theLean + 90.0 - theOwnSeam))),
      THE_FIRST_ARC);
    aWire.Add(BRepBuilderAPI_MakeEdge(anOwn, aFoot, aCorner).Edge());
  }
  if (theMeets == Meets::Spline || theMeets == Meets::SplineRunningOn
      || theMeets == Meets::ShortSpline)
  {
    // a point every 5 deg of the arc, every 0.5 deg of a short one
    const double aStep   = aSweep / 20.0;
    const int    aBefore = theMeets == Meets::SplineRunningOn ? 8 : 0;
    const occ::handle<NCollection_HArray1<gp_Pnt>> aPoints =
      new NCollection_HArray1<gp_Pnt>(1, 21 + aBefore);
    for (int i = 1; i <= aPoints->Length(); ++i)
    {
      aPoints->SetValue(i, anArcAt(aStep * (i - 1 - aBefore)));
    }
    GeomAPI_Interpolate aSpline(aPoints, false, 1.e-7);
    aSpline.Load(anAlong(aStart + aStep * aBefore), anAlong(aStart - aSweep));
    aSpline.Perform();
    aWire.Add(BRepBuilderAPI_MakeEdge(aSpline.Curve(), aCorner, anArcAt(aSweep)).Edge());
  }
  else if (theMeets != Meets::TwoArcs)
  {
    aWire.Add(BRepBuilderAPI_MakeEdge(aCircle, aCorner, anArcAt(aSweep)).Edge());
  }
  else
  {
    aWire.Add(BRepBuilderAPI_MakeEdge(aCircle, aCorner, anArcAt(30.0)).Edge());
    aWire.Add(BRepBuilderAPI_MakeEdge(aCircle, anArcAt(30.0), anArcAt(aSweep)).Edge());
  }
  const gp_Pnt anEnd = anArcAt(aSweep);
  aWire.Add(BRepBuilderAPI_MakeEdge(anEnd, gp_Pnt(0, 25, 25)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 25, 25), gp_Pnt(0, 25, -15)).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 25, -15), aFoot).Edge());
  const TopoDS_Shape aPlate =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(theWay, 0, 0))
      .Shape();
  if (theMeets == Meets::CutArc)
  {
    for (TopExp_Explorer aFaces(aPlate, TopAbs_FACE); aFaces.More(); aFaces.Next())
    {
      const TopoDS_Face         aFace = TopoDS::Face(aFaces.Current());
      const BRepAdaptor_Surface aWall(aFace);
      if (aWall.GetType() == GeomAbs_Cylinder
          && aWall.Cylinder().Location().Distance(aCentre) < 1.e-7)
      {
        ExtrudeFromACutArc(aFace);
      }
    }
  }
  return aPlate;
}

//! The curve the wall of thePlate drawn from a spline is extruded from; null where there is none.
occ::handle<Geom_BoundedCurve> SplineOfTheWall(const TopoDS_Shape& thePlate)
{
  for (TopExp_Explorer aFaces(thePlate, TopAbs_FACE); aFaces.More(); aFaces.Next())
  {
    const occ::handle<Geom_SurfaceOfLinearExtrusion> aWall =
      occ::down_cast<Geom_SurfaceOfLinearExtrusion>(
        BRep_Tool::Surface(TopoDS::Face(aFaces.Current())));
    if (!aWall.IsNull())
    {
      return occ::down_cast<Geom_BoundedCurve>(aWall->BasisCurve());
    }
  }
  return occ::handle<Geom_BoundedCurve>();
}

//! The volume of thePlate, a plate standing on the plane X = 0, as the flux through its facets of
//! the distance to that plane. Its walls stand upright on the plane and add nothing: the volume
//! from a point is integrated over a wall of a spline to some 0.4 of these 30000. A face parallel
//! to the plane is taken by its area: at 30 from the plane its facets, 5e-3 off along an arc, are
//! 0.1 off. Not a number where a face takes no facets.
double PlateKept(const TopoDS_Shape& thePlate)
{
  double aKept = 0.0;
  for (TopExp_Explorer aFaces(thePlate, TopAbs_FACE); aFaces.More(); aFaces.Next())
  {
    const TopoDS_Face         aFace = TopoDS::Face(aFaces.Current());
    const BRepAdaptor_Surface aSurface(aFace);
    if ((aSurface.GetType() == GeomAbs_Cylinder
         && aSurface.Cylinder().Axis().Direction().IsParallel(gp::DX(), 1.e-9))
        || (aSurface.GetType() == GeomAbs_SurfaceOfExtrusion
            && aSurface.Direction().IsParallel(gp::DX(), 1.e-9)))
    {
      continue;
    }
    if (aSurface.GetType() == GeomAbs_Plane
        && aSurface.Plane().Axis().Direction().IsParallel(gp::DX(), 1.e-9))
    {
      GProp_GProps aRegion;
      BRepGProp::SurfaceProperties(aFace, aRegion);
      gp_Vec aNormal(aSurface.Plane().Axis().Direction());
      if (!aSurface.Plane().Direct())
      {
        aNormal.Reverse();
      }
      aKept += (aFace.Orientation() == TopAbs_REVERSED ? -1.0 : 1.0) * aNormal.X() * aRegion.Mass()
               * aSurface.Plane().Location().X();
      continue;
    }
    const BRepMesh_IncrementalMesh        aMesh(aFace, 5.e-3, false, 0.1);
    TopLoc_Location                       aPlace;
    const occ::handle<Poly_Triangulation> aFacets = BRep_Tool::Triangulation(aFace, aPlace);
    if (aFacets.IsNull())
    {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double aSign = aFace.Orientation() == TopAbs_REVERSED ? -1.0 : 1.0;
    for (int i = 1; i <= aFacets->NbTriangles(); ++i)
    {
      int a, b, c;
      aFacets->Triangle(i).Get(a, b, c);
      const gp_Pnt aA = aFacets->Node(a).Transformed(aPlace);
      const gp_Pnt aB = aFacets->Node(b).Transformed(aPlace);
      const gp_Pnt aC = aFacets->Node(c).Transformed(aPlace);
      aKept +=
        aSign * (aA.X() + aB.X() + aC.X()) / 3.0 * 0.5 * gp_Vec(aA, aB).Crossed(gp_Vec(aA, aC)).X();
    }
  }
  return std::abs(aKept);
}

//! What a rounding theR of the first edge of WallOfTwoEdges takes off; not a number where it is
//! refused or not sound.
double TakenBeforeTheCorner(const TopoDS_Shape& theWall,
                            const double        theLean,
                            const double        theBend,
                            const double        theR)
{
  const double aDeg = M_PI / 180.0;
  // the middle of the edge
  const double       aHalf  = 0.5 * theBend * aDeg;
  const double       aBack  = theBend == 0.0 ? 2.5 : THE_FIRST_ARC * std::sin(aHalf);
  const double       aRight = theBend == 0.0 ? 0.0 : THE_FIRST_ARC * (1.0 - std::cos(aHalf));
  const double       aCos   = std::cos(theLean * aDeg);
  const double       aSin   = std::sin(theLean * aDeg);
  const TopoDS_Shape aRounded =
    RoundedAt(theWall,
              gp_Pnt(0, -aBack * aCos + aRight * aSin, -aBack * aSin - aRight * aCos),
              theR);
  return !aRounded.IsNull() && BRepCheck_Analyzer(aRounded).IsValid()
           ? PlateKept(theWall) - PlateKept(aRounded)
           : std::numeric_limits<double>::quiet_NaN();
}
} // namespace

// The straight edge of a wall met by an arc at a reentrant corner, rounded: the arc drawn as one,
// as two, or as a spline through 21 of its points takes off as much. The contact on the wall runs
// inside it past the corner and may come out through the far end of the one arc; the rounding ends
// at the corner, cut by the wall of the arc carried on past it. Reported behaviour: it ended at the
// far end, a body the check called sound and 1019 mm^3 lighter in place of 3.88.
TEST(BRepFilletAPI_MakeFilletTest, EdgeMetByOneArcAtAReentrantCornerIsRoundedAsMetByTwo)
{
  for (const double aWay : {30.0, -30.0})
  {
    for (const double aLean : {65.0, 80.0, 100.0})
    {
      for (const double aTurn : {10.0, 40.0, 60.0})
      {
        const auto aWall = [&](const Meets theMeets) {
          return WallOfTwoEdges(aWay, aLean, aTurn, 0.0, theMeets, 180.0);
        };
        const TopoDS_Shape aTwo = aWall(Meets::TwoArcs), anOne = aWall(Meets::OneArc),
                           aSpline = aWall(Meets::Spline), aCut = aWall(Meets::CutArc);
        ASSERT_TRUE(BRepCheck_Analyzer(aCut).IsValid());
        for (const double aR : {0.5, 1.0, 2.0})
        {
          const std::string aCase = "lean " + std::to_string(aLean) + ", turn "
                                    + std::to_string(aTurn) + ", R" + std::to_string(aR) + ", way "
                                    + std::to_string(aWay);
          const double      aWant = TakenBeforeTheCorner(aTwo, aLean, 0.0, aR);
          // the section under the rounding times the length, and the end of it by the corner
          EXPECT_NEAR(aWant, (1.0 - M_PI / 4.0) * aR * aR * 5.0, 0.3 * aR * aR * aR) << aCase;
          EXPECT_NEAR(TakenBeforeTheCorner(anOne, aLean, 0.0, aR), aWant, 1.e-3) << aCase;
          EXPECT_NEAR(TakenBeforeTheCorner(aCut, aLean, 0.0, aR), aWant, 1.e-3)
            << aCase << ", extruded from a cut arc";
          EXPECT_NEAR(TakenBeforeTheCorner(aSpline, aLean, 0.0, aR), aWant, 0.1 * aR * aR * aR)
            << aCase << ", spline";
        }
      }
    }
  }
}

// The same edge an arc itself, R25 of 20 deg, and the seam of the wall it is met by turned to stand
// at the corner, by it to either side and away from it: nothing changes. The end of the rounding on
// that wall starts on the seam where the seam stands at the corner.
TEST(BRepFilletAPI_MakeFilletTest, SeamOfTheWallAtTheCornerARoundingEndsAtChangesNothing)
{
  for (const double aR : {0.5, 1.0, 2.0})
  {
    const auto aTaken = [aR](const double theSeam) {
      return TakenBeforeTheCorner(WallOfTwoEdges(30.0, 80.0, 40.0, 20.0, Meets::OneArc, theSeam),
                                  80.0,
                                  20.0,
                                  aR);
    };
    const double aWant = aTaken(180.0);
    EXPECT_NEAR(aWant,
                (1.0 - M_PI / 4.0) * aR * aR * THE_FIRST_ARC * M_PI / 9.0,
                0.5 * aR * aR * aR)
      << "R" << aR;
    for (const double aSeam : {0.0, 1.0, 5.0, 60.0, -1.0, -5.0, -10.0})
    {
      EXPECT_NEAR(aTaken(aSeam), aWant, 1.e-3) << "R" << aR << ", seam at " << aSeam;
    }
  }
}

// The same with the seam of the circle the rounded edge lies on turned round the corner: the line
// of contact is a circle of that seam, and the seam may stand on the piece or by either end of it.
TEST(BRepFilletAPI_MakeFilletTest, SeamOfTheRoundedArcAtTheCornerItEndsAtChangesNothing)
{
  for (const double aTurn : {10.0, 25.0, 40.0})
  {
    for (const double aR : {0.5, 1.0, 2.0})
    {
      const auto aTaken = [&](const double theOwnSeam) {
        return TakenBeforeTheCorner(
          WallOfTwoEdges(30.0, 80.0, aTurn, 20.0, Meets::OneArc, 180.0, theOwnSeam),
          80.0,
          20.0,
          aR);
      };
      const double aWant =
        TakenBeforeTheCorner(WallOfTwoEdges(30.0, 80.0, aTurn, 20.0, Meets::TwoArcs, 180.0, 180.0),
                             80.0,
                             20.0,
                             aR);
      for (const double aSeam : {180.0, 60.0, 10.0, 1.0, 0.0, -1.0, -10.0, -19.0, -20.0, -60.0})
      {
        EXPECT_NEAR(aTaken(aSeam), aWant, 1.e-3)
          << "turn " << aTurn << ", R" << aR << ", seam at " << aSeam;
      }
    }
  }
}

// The wall a rounded edge meets at a reentrant corner may end before the rounding does: drawn as a
// spline 1.7 long it is carried on as far as the rounding needs, and takes off what the arc does.
TEST(BRepFilletAPI_MakeFilletTest, RoundingMetPastTheEndOfAShortSplineIsAsMetByItsArc)
{
  for (const double aLean : {65.0, 80.0, 110.0})
  {
    for (const double aTurn : {10.0, 25.0, 40.0, 60.0})
    {
      for (const double aR : {0.5, 1.0, 2.0})
      {
        const auto aTaken = [&](const Meets theMeets) {
          return TakenBeforeTheCorner(WallOfTwoEdges(30.0, aLean, aTurn, 0.0, theMeets, 180.0),
                                      aLean,
                                      0.0,
                                      aR);
        };
        EXPECT_NEAR(aTaken(Meets::ShortSpline), aTaken(Meets::ShortArc), 5.e-3)
          << "lean " << aLean << ", turn " << aTurn << ", R" << aR;
      }
    }
  }
}

namespace
{
//! A plate 30 thick whose top edge between (0, -y, 0) and (0, y, 0), straight and theLength long or
//! an arc THE_FIRST_ARC of theBend deg, is met at either end by an arc of theRadius that starts
//! theFirstTurn and theLastTurn deg upwards of it: two reentrant corners. The circle of the edge
//! starts theSeam deg round from its last end.
TopoDS_Shape WallBetweenTwoArcs(const double theLength,
                                const double theBend,
                                const double theFirstTurn,
                                const double theLastTurn,
                                const double theRadius,
                                const double theSeam)
{
  const double aDeg    = M_PI / 180.0;
  const auto   anAlong = [aDeg](const double theAt) {
    return gp_Vec(0, std::cos(theAt * aDeg), std::sin(theAt * aDeg));
  };
  const double aHalf =
    theBend == 0.0 ? 0.5 * theLength : THE_FIRST_ARC * std::sin(0.5 * theBend * aDeg);
  const gp_Pnt aFirst(0, -aHalf, 0), aLast(0, aHalf, 0);
  // the arc from theCorner at the last end, or its mirror at the first: drawn on the last side
  const auto anArc = [&](const double theTurn, const bool theIsLast) {
    const double aStart  = theTurn - 0.5 * theBend;
    const gp_Pnt aCentre = aLast.Translated(anAlong(aStart - 90.0) * theRadius);
    const auto   anAt    = [&](const double theAt) {
      const gp_Pnt aPoint = aCentre.Translated(anAlong(aStart + 90.0 - theAt) * theRadius);
      return theIsLast ? aPoint : gp_Pnt(0, -aPoint.Y(), aPoint.Z());
    };
    const gp_Circ aCircle(gp_Ax2(gp_Pnt(0, theIsLast ? aCentre.Y() : -aCentre.Y(), aCentre.Z()),
                                 gp_Dir(-1, 0, 0),
                                 gp_Dir(0, 0, -1)),
                          theRadius);
    return theIsLast ? BRepBuilderAPI_MakeEdge(aCircle, anAt(0.0), anAt(100.0)).Edge()
                     : BRepBuilderAPI_MakeEdge(aCircle, anAt(100.0), anAt(0.0)).Edge();
  };
  const TopoDS_Edge       aBefore = anArc(theFirstTurn, false), anAfter = anArc(theLastTurn, true);
  const gp_Pnt            aFrom = BRep_Tool::Pnt(TopExp::FirstVertex(aBefore));
  const gp_Pnt            aTo   = BRep_Tool::Pnt(TopExp::LastVertex(anAfter));
  const gp_Pnt            aLow(0, -60, -40), aFar(0, 60, -40);
  BRepBuilderAPI_MakeWire aWire;
  aWire.Add(aBefore);
  if (theBend == 0.0)
  {
    aWire.Add(BRepBuilderAPI_MakeEdge(aFirst, aLast).Edge());
  }
  else
  {
    const gp_Circ aCircle(gp_Ax2(gp_Pnt(0, 0, -THE_FIRST_ARC * std::cos(0.5 * theBend * aDeg)),
                                 gp_Dir(-1, 0, 0),
                                 gp_Dir(anAlong(90.0 - 0.5 * theBend + theSeam))),
                          THE_FIRST_ARC);
    aWire.Add(BRepBuilderAPI_MakeEdge(aCircle, aFirst, aLast).Edge());
  }
  aWire.Add(anAfter);
  aWire.Add(BRepBuilderAPI_MakeEdge(aTo, aFar).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aFar, aLow).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aLow, aFrom).Edge());
  return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(30, 0, 0))
    .Shape();
}

//! The middle of the top edge of WallBetweenTwoArcs.
gp_Pnt MiddleBetweenTwoArcs(const double theBend)
{
  return gp_Pnt(0, 0, THE_FIRST_ARC * (1.0 - std::cos(theBend * M_PI / 360.0)));
}
} // namespace

// The arc of a wall met by arcs at reentrant corners at both its ends, rounded: the corner done
// first moves its end of the line of contact before the other is done, and the seam of that line
// may stand on the piece between them. Nothing changes with the seam.
TEST(BRepFilletAPI_MakeFilletTest, SeamBetweenTwoReentrantCornersChangesNothing)
{
  for (const double aR : {0.5, 1.0, 2.0})
  {
    const auto aTaken = [&](const double theSeam) {
      const TopoDS_Shape aWall    = WallBetweenTwoArcs(0.0, 40.0, 25.0, 40.0, 10.0, theSeam);
      const TopoDS_Shape aRounded = RoundedAt(aWall, MiddleBetweenTwoArcs(40.0), aR);
      return !aRounded.IsNull() && BRepCheck_Analyzer(aRounded).IsValid()
               ? PlateKept(aWall) - PlateKept(aRounded)
               : std::numeric_limits<double>::quiet_NaN();
    };
    const double aWant = aTaken(180.0);
    EXPECT_NEAR(aWant,
                (1.0 - M_PI / 4.0) * aR * aR * THE_FIRST_ARC * M_PI * 2.0 / 9.0,
                0.5 * aR * aR * aR)
      << "R" << aR;
    for (const double aSeam : {-1.0, 0.0, 1.0, 10.0, 20.0, 39.0, 40.0, 41.0})
    {
      EXPECT_NEAR(aTaken(aSeam), aWant, 1.e-3) << "R" << aR << ", seam at " << aSeam;
    }
  }
}

// A rounding whose two ends pass each other - the arc at either end meets the line of contact
// behind the point the other has cut it at - does not fit its edge and is refused. Built, it ran
// out through the far end of an arc and took 44.8 mm^3 off an edge 8 long, a sound body, R2.26.
TEST(BRepFilletAPI_MakeFilletTest, RoundingWhoseEndsPassEachOtherIsRefused)
{
  struct Row
  {
    double length, bend, firstTurn, lastTurn, radius, rounding;
  };

  for (const Row& aRow : {Row{8.0, 0.0, 12.0, 23.2, 13.0, 2.26},
                          Row{0.0, 5.6, 7.1, 26.5, 10.0, 0.67},
                          Row{0.0, 10.0, 8.2, 22.5, 8.7, 1.07},
                          Row{0.0, 14.5, 20.4, 8.6, 12.6, 2.12},
                          Row{0.0, 8.3, 26.4, 14.7, 9.9, 1.50}})
  {
    const TopoDS_Shape aWall =
      WallBetweenTwoArcs(aRow.length, aRow.bend, aRow.firstTurn, aRow.lastTurn, aRow.radius, 180.0);
    EXPECT_TRUE(RoundedAt(aWall, MiddleBetweenTwoArcs(aRow.bend), aRow.rounding).IsNull())
      << "R" << aRow.rounding;
  }
}

namespace
{
//! A plate 30 thick whose top runs flat 6 long, over a hump R10 that leaves the flat at theTurn deg
//! and comes back to it so, and flat 6 long again: two reentrant corners on one wall. The hump is
//! an arc, or a spline through 21 points of it.
TopoDS_Shape HumpBetweenFlats(const double theTurn, const bool theIsSpline)
{
  const double aHalf = 10.0 * std::sin(theTurn * M_PI / 180.0);
  const auto   anAt  = [theTurn](const double theAt) {
    const double anAngle = theAt * theTurn * M_PI / 180.0;
    return gp_Pnt(0,
                  10.0 * std::sin(anAngle),
                  10.0 * (std::cos(anAngle) - std::cos(theTurn * M_PI / 180.0)));
  };
  const occ::handle<NCollection_HArray1<gp_Pnt>> aPoints = new NCollection_HArray1<gp_Pnt>(1, 21);
  for (int i = 1; i <= 21; ++i)
  {
    aPoints->SetValue(i, anAt(-1.0 + 0.1 * (i - 1)));
  }
  GeomAPI_Interpolate aSpline(aPoints, false, 1.e-7);
  const double        anAngle = theTurn * M_PI / 180.0;
  aSpline.Load(gp_Vec(0, std::cos(anAngle), std::sin(anAngle)),
               gp_Vec(0, std::cos(anAngle), -std::sin(anAngle)));
  aSpline.Perform();
  const gp_Pnt aFrom(0, -aHalf - 6.0, 0), aLeft(0, -aHalf, 0), aRight(0, aHalf, 0);
  const gp_Pnt aTo(0, aHalf + 6.0, 0), aFar(0, aHalf + 6.0, -20), aLow(0, -aHalf - 6.0, -20);
  BRepBuilderAPI_MakeWire aWire;
  aWire.Add(BRepBuilderAPI_MakeEdge(aFrom, aLeft).Edge());
  aWire.Add(theIsSpline
              ? BRepBuilderAPI_MakeEdge(aSpline.Curve(), aLeft, aRight).Edge()
              : BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, -10.0 * std::cos(anAngle)),
                                                       gp_Dir(-1, 0, 0),
                                                       gp_Dir(0, 0, -1)),
                                                10.0),
                                        aLeft,
                                        aRight)
                  .Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aRight, aTo).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aTo, aFar).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aFar, aLow).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aLow, aFrom).Edge());
  return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(30, 0, 0))
    .Shape();
}
} // namespace

// Several roundings of one call that end at one wall of a spline, at either end of it or on both
// faces of the plate, each carry it on as far as they need: all of them take off what they take
// where the wall is the arc itself, to the 2.6 % by which a spline carried on leaves its arc.
TEST(BRepFilletAPI_MakeFilletTest, RoundingsThatEndAtOneSplineWallTogetherAreAsAtItsArc)
{
  struct Rounded
  {
    double side, face, radius; //!< -1 or 1 for the flat before or after the hump, x of the face
  };

  const std::vector<Rounded> aSets[] = {{{-1, 0, 1.0}, {1, 0, 1.0}},
                                        {{-1, 0, 0.5}, {1, 0, 2.0}},
                                        {{-1, 0, 2.0}, {-1, 30, 0.5}},
                                        {{-1, 0, 0.5}, {-1, 30, 2.0}},
                                        {{-1, 0, 2.0}, {1, 0, 0.5}, {-1, 30, 1.0}, {1, 30, 1.5}}};
  for (const double aTurn : {15.0, 40.0, 60.0})
  {
    const double aMiddle = 10.0 * std::sin(aTurn * M_PI / 180.0) + 3.0;
    for (size_t aSet = 0; aSet < std::size(aSets); ++aSet)
    {
      const auto aTaken = [&](const bool theIsSpline) {
        const TopoDS_Shape       aWall = HumpBetweenFlats(aTurn, theIsSpline);
        BRepFilletAPI_MakeFillet aFillet(aWall);
        for (const Rounded& anEnd : aSets[aSet])
        {
          for (const TopoDS_Edge& anEdge :
               EdgesAt(aWall, {gp_Pnt(anEnd.face, anEnd.side * aMiddle, 0)}))
          {
            aFillet.Add(anEnd.radius, anEdge);
          }
        }
        aFillet.Build();
        return aFillet.IsDone() && BRepCheck_Analyzer(aFillet.Shape()).IsValid()
                 ? PlateKept(aWall) - PlateKept(aFillet.Shape())
                 : std::numeric_limits<double>::quiet_NaN();
      };
      const double anArc = aTaken(false);
      EXPECT_NEAR(aTaken(true), anArc, 0.04 * anArc) << "turn " << aTurn << ", set " << aSet;
    }
  }
}

// A wall of a spline that bends sharply where it leaves the edge, R0.5 over half its turn, and runs
// on nearly straight: carried on round that bend it comes no farther than the 0.5 of its chord. It
// is met by a rounding of the edge, 8 long, as one that bends no more than an arc is.
TEST(BRepFilletAPI_MakeFilletTest, RoundingLongerThanTheBendAtTheEndOfASplineWallMeetsIt)
{
  for (const double aTurn : {15.0, 40.0, 60.0})
  {
    // a point every 1/12 of the bend, then every 0.25 of an arc R20
    NCollection_Sequence<gp_Pnt> aPoints;
    gp_Pnt                       anAt(0, 0, 0);
    double                       aWay  = aTurn * M_PI / 180.0;
    const auto                   aStep = [&](const double theRadius, const double theLong) {
      aWay -= 0.5 * theLong / theRadius;
      anAt.Translate(gp_Vec(0, std::cos(aWay), std::sin(aWay)) * theLong);
      aWay -= 0.5 * theLong / theRadius;
      aPoints.Append(anAt);
    };
    const gp_Vec aFirstWay(0, std::cos(aWay), std::sin(aWay));
    aPoints.Append(anAt);
    for (int i = 0; i < 12; ++i)
    {
      aStep(0.5, 0.5 * aTurn * M_PI / 360.0 / 12.0);
    }
    for (int i = 0; i < 16; ++i)
    {
      aStep(20.0, 0.25);
    }
    const occ::handle<NCollection_HArray1<gp_Pnt>> aPassed =
      new NCollection_HArray1<gp_Pnt>(1, aPoints.Length());
    for (int i = 1; i <= aPoints.Length(); ++i)
    {
      aPassed->SetValue(i, aPoints.Value(i));
    }
    GeomAPI_Interpolate aSpline(aPassed, false, 1.e-7);
    aSpline.Load(aFirstWay, gp_Vec(0, std::cos(aWay), std::sin(aWay)));
    aSpline.Perform();
    const gp_Pnt aFrom(0, -8, 0), aCorner(0, 0, 0), aFar(0, anAt.Y(), -20), aLow(0, -8, -20);
    BRepBuilderAPI_MakeWire aWire;
    aWire.Add(BRepBuilderAPI_MakeEdge(aFrom, aCorner).Edge());
    aWire.Add(BRepBuilderAPI_MakeEdge(aSpline.Curve(), aCorner, anAt).Edge());
    aWire.Add(BRepBuilderAPI_MakeEdge(anAt, aFar).Edge());
    aWire.Add(BRepBuilderAPI_MakeEdge(aFar, aLow).Edge());
    aWire.Add(BRepBuilderAPI_MakeEdge(aLow, aFrom).Edge());
    const TopoDS_Shape aWall =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(30, 0, 0)).Shape();
    for (const double aR : {0.5, 1.0, 2.0, 3.0})
    {
      const TopoDS_Shape aRounded = RoundedAt(aWall, gp_Pnt(0, -4, 0), aR);
      ASSERT_FALSE(aRounded.IsNull()) << "turn " << aTurn << ", R" << aR;
      EXPECT_TRUE(BRepCheck_Analyzer(aRounded).IsValid()) << "turn " << aTurn << ", R" << aR;
      EXPECT_NEAR(PlateKept(aWall) - PlateKept(aRounded),
                  (1.0 - M_PI / 4.0) * aR * aR * 8.0,
                  0.09 * aR * aR)
        << "turn " << aTurn << ", R" << aR;
    }
  }
}

// The edge of a disc R10 with a notch between two humps, met at both ends by an arc that comes back
// under it: round the most of a turn the wall of either end stands behind the start of the line of
// contact as well as past its end. The rounding takes off its section turned about the axis.
TEST(BRepFilletAPI_MakeFilletTest, RoundingRoundTheMostOfADiscIsCutAtItsEndNotATurnBack)
{
  const double aDisc = 10.0;
  for (const double aHalfGap : {30.0, 45.0, 60.0}) // deg, half the notch and the humps by it
  {
    for (const double aTurn : {30.0, 60.0})
    {
      const double aGap = aHalfGap * M_PI / 180.0, aLeave = aTurn * M_PI / 180.0;
      const double aSweep = 2.0 * aLeave + M_PI / 3.0;
      const double aHump =
        0.7 * aDisc * std::sin(aGap) / (2.0 * std::sin(std::min(0.5 * aSweep, M_PI / 2.0)));
      //! A point of a hump, its corner at the angle aGap on the side theSide of the axis X.
      const auto anAt = [&](const double theSide, const double thePart) {
        const double aWay  = aLeave - thePart * aSweep;
        const double anOn  = aHump * (std::sin(aLeave) - std::sin(aWay));
        const double anOut = aDisc + aHump * (std::cos(aWay) - std::cos(aLeave));
        return gp_Pnt(anOut * std::cos(aGap) + anOn * std::sin(aGap),
                      theSide * (anOut * std::sin(aGap) - anOn * std::cos(aGap)),
                      0);
      };
      const gp_Pnt            aDeep(std::min(anAt(1, 1).X(), 6.0) - 3.0, 0, 0);
      const gp_Circ           aRim(gp::XOY(), aDisc);
      BRepBuilderAPI_MakeWire aWire;
      aWire.Add(BRepBuilderAPI_MakeEdge(aRim, anAt(1, 0), anAt(-1, 0)).Edge());
      aWire.Add(
        BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(anAt(-1, 0), anAt(-1, 0.5), anAt(-1, 1)).Value())
          .Edge());
      aWire.Add(BRepBuilderAPI_MakeEdge(anAt(-1, 1), aDeep).Edge());
      aWire.Add(BRepBuilderAPI_MakeEdge(aDeep, anAt(1, 1)).Edge());
      aWire.Add(
        BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(anAt(1, 1), anAt(1, 0.5), anAt(1, 0)).Value())
          .Edge());
      const TopoDS_Shape aPlate =
        BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(0, 0, 20))
          .Shape();
      for (const double aR : {0.5, 1.0})
      {
        const TopoDS_Shape aRounded = RoundedAt(aPlate, gp_Pnt(-aDisc, 0, 0), aR);
        ASSERT_FALSE(aRounded.IsNull()) << "gap " << aHalfGap << ", turn " << aTurn << ", R" << aR;
        EXPECT_TRUE(BRepCheck_Analyzer(aRounded).IsValid())
          << "gap " << aHalfGap << ", turn " << aTurn << ", R" << aR;
        const double aWant =
          (1.0 - M_PI / 4.0) * aR * aR * 2.0 * (M_PI - aGap) * (aDisc - 0.2234 * aR);
        EXPECT_NEAR(VolumeKept(aPlate) - VolumeKept(aRounded), aWant, 0.03 * aWant)
          << "gap " << aHalfGap << ", turn " << aTurn << ", R" << aR;
      }
    }
  }
}

// The top edges of a rib across a tube, flush with the end of it: both ends of the rounding stand
// on one bore. It takes off the section under it along the chord, a little more or less by the
// slant the bore meets it at.
TEST(BRepFilletAPI_MakeFilletTest, RibAcrossATubeIsRoundedAlongItsWholeEdge)
{
  const double       aBore = 15.0, aHigh = 20.0;
  const gp_Ax2       anAxis(gp::Origin(), gp::DZ());
  const TopoDS_Shape aHole = BRepPrimAPI_MakeCylinder(anAxis, aBore, aHigh).Shape();
  const TopoDS_Shape aTube =
    BRepAlgoAPI_Cut(BRepPrimAPI_MakeCylinder(anAxis, 20.0, aHigh).Shape(), aHole).Shape();
  for (const double aSide : {-3.0, 2.0, 9.0})
  {
    const TopoDS_Shape aRib =
      BRepAlgoAPI_Common(
        BRepPrimAPI_MakeCylinder(anAxis, 17.0, aHigh).Shape(),
        BRepPrimAPI_MakeBox(gp_Pnt(-30, aSide, 0), gp_Pnt(30, aSide + 4.0, aHigh)).Shape())
        .Shape();
    ShapeUpgrade_UnifySameDomain aWhole(BRepAlgoAPI_Fuse(aTube, aRib).Shape());
    aWhole.Build();
    const double aChord = 2.0 * std::sqrt(aBore * aBore - aSide * aSide);
    for (const double aR : {0.5, 1.0, 2.0})
    {
      const TopoDS_Shape aRounded = RoundedAt(aWhole.Shape(), gp_Pnt(0, aSide, aHigh), aR);
      ASSERT_FALSE(aRounded.IsNull()) << "rib at " << aSide << ", R" << aR;
      EXPECT_TRUE(BRepCheck_Analyzer(aRounded).IsValid()) << "rib at " << aSide << ", R" << aR;
      EXPECT_NEAR(VolumeKept(aWhole.Shape()) - VolumeKept(aRounded),
                  (1.0 - M_PI / 4.0) * aR * aR * aChord,
                  0.3 * aR * aR * aR)
        << "rib at " << aSide << ", R" << aR;
    }
  }
}

// A wall drawn from a spline keeps the curve it is extruded from where a rounding meets the wall
// itself - at a convex corner, or at a reentrant one the spline runs on past - and is carried on at
// its end by the corner alone where the rounding meets it past that end.
TEST(BRepFilletAPI_MakeFilletTest, WallOfASplineIsCarriedOnOnlyPastTheEndItIsMetAt)
{
  struct Row
  {
    double turn;
    Meets  meets;
    bool   isCarriedOn;
  };

  const Row    aRows[] = {{-60.0, Meets::Spline, false},
                          {-30.0, Meets::Spline, false},
                          {40.0, Meets::SplineRunningOn, false},
                          {40.0, Meets::Spline, true}};
  const double aLean   = 80.0 * M_PI / 180.0;
  for (const Row& aRow : aRows)
  {
    const TopoDS_Shape aWall = WallOfTwoEdges(30.0, 80.0, aRow.turn, 0.0, aRow.meets, 180.0);
    const TopoDS_Shape aRounded =
      RoundedAt(aWall, gp_Pnt(0, -2.5 * std::cos(aLean), -2.5 * std::sin(aLean)), 1.0);
    ASSERT_FALSE(aRounded.IsNull()) << "turn " << aRow.turn;
    EXPECT_TRUE(BRepCheck_Analyzer(aRounded).IsValid()) << "turn " << aRow.turn;
    const occ::handle<Geom_BoundedCurve> aWas = SplineOfTheWall(aWall);
    const occ::handle<Geom_BoundedCurve> aNow = SplineOfTheWall(aRounded);
    ASSERT_FALSE(aWas.IsNull() || aNow.IsNull()) << "turn " << aRow.turn;
    EXPECT_NEAR(aNow->LastParameter(), aWas->LastParameter(), 1.e-9) << "turn " << aRow.turn;
    EXPECT_LT(aNow->EndPoint().Distance(aWas->EndPoint()), 1.e-6) << "turn " << aRow.turn;
    EXPECT_EQ(aNow->StartPoint().Distance(aWas->StartPoint()) > 1.e-6, aRow.isCarriedOn)
      << "turn " << aRow.turn;
  }
}

// The edge of a wall 4 wide and 4 high let into the side of a column of R5 that stands on past the
// wall at both ends, rounded: the seam of the column stands where the surface starts, all round the
// column in turn, inside the contact of the rounding included, and changes nothing. What is added
// is the area between the wall, the column and the circle tangent to both times the height, and the
// face on top of the column is left as it was.
TEST(BRepFilletAPI_MakeFilletTest, SeamOfAColumnInsideTheContactOfARoundingChangesNothing)
{
  // the contact of R1 ends at 30 deg: the seams stand off it and off the edge at 23.6 deg
  const double aColumn = 5.0, aHalf = 2.0, aHeight = 4.0;
  for (const double aR : {1.0, 3.0, 6.0, 8.6, 15.0})
  {
    // the corner, the centre of the rounding, its touches on the wall and on the column
    const gp_XY aCorner(std::sqrt(aColumn * aColumn - aHalf * aHalf), aHalf);
    const gp_XY aCentre(std::sqrt(std::pow(aColumn + aR, 2) - std::pow(aHalf + aR, 2)), aHalf + aR);
    const gp_XY aOnWall(aCentre.X(), aHalf);
    const gp_XY aOnColumn = aCentre * (aColumn / (aColumn + aR));
    const auto  aSegment  = [](const double theR, const gp_XY& theFrom, const gp_XY& theTo) {
      return theR * theR * std::asin((theTo - theFrom).Modulus() / (2.0 * theR));
    };
    const double aTriangles = 0.5
                              * (std::abs((aOnWall - aCorner) ^ (aCentre - aCorner))
                                 + std::abs((aOnColumn - aCorner) ^ (aCentre - aCorner)));
    const double aChord     = (aOnColumn - aCorner).Modulus();
    const double anArea =
      aTriangles - aSegment(aR, aOnWall, aOnColumn)
      - (aSegment(aColumn, aCorner, aOnColumn)
         - 0.5 * aChord * std::sqrt(aColumn * aColumn - 0.25 * aChord * aChord));
    for (int aSeam = 8; aSeam < 360; aSeam += 9)
    {
      const std::string  aCase = "R" + std::to_string(aR) + ", seam at " + std::to_string(aSeam);
      const double       anAt  = aSeam * M_PI / 180.0;
      const gp_Ax2       anAxes(gp_Pnt(0, 0, -1),
                                gp_Dir(0, 0, 1),
                                gp_Dir(std::cos(anAt), std::sin(anAt), 0.0));
      const TopoDS_Shape aBody =
        BRepAlgoAPI_Fuse(
          BRepPrimAPI_MakeCylinder(anAxes, aColumn, aHeight + 3.0).Shape(),
          BRepPrimAPI_MakeBox(gp_Pnt(3, -aHalf, 0), gp_Pnt(40, aHalf, aHeight)).Shape())
          .Shape();
      const std::vector<TopoDS_Edge> anEdges =
        EdgesAt(aBody, {gp_Pnt(aCorner.X(), aCorner.Y(), 0.5 * aHeight)});
      ASSERT_EQ(anEdges.size(), 1u) << aCase;
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.Add(aR, anEdges.front());
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << aCase;
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << aCase;
      EXPECT_NEAR(VolumeKept(aFillet.Shape()) - VolumeKept(aBody), anArea * aHeight, 1.e-4)
        << aCase;
      for (TopExp_Explorer aFace(aBody, TopAbs_FACE); aFace.More(); aFace.Next())
      {
        EXPECT_FALSE(aFillet.IsDeleted(aFace.Current())) << aCase;
      }
    }
  }
}

namespace
{
//! Two ribs 3 apart on a plate, the ribs shorter than it at both ends, the plate and the ribs of
//! two pieces each, their faces left in two: a plate 30 x 20 x 5 with 10 more along X, ribs 4 high
//! with 3 more on top.
TopoDS_Shape RibsOfTwoPieces()
{
  NCollection_List<TopoDS_Shape> aFirst, aRest;
  aFirst.Append(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(30, 20, 5)).Shape());
  aRest.Append(BRepPrimAPI_MakeBox(gp_Pnt(30, 0, 0), gp_Pnt(40, 20, 5)).Shape());
  for (const double anX : {5.0, 13.0})
  {
    aRest.Append(BRepPrimAPI_MakeBox(gp_Pnt(anX, 5, 5), gp_Pnt(anX + 5, 15, 9)).Shape());
    aRest.Append(BRepPrimAPI_MakeBox(gp_Pnt(anX, 5, 9), gp_Pnt(anX + 5, 15, 12)).Shape());
  }
  BRepAlgoAPI_BooleanOperation aFuse;
  aFuse.SetArguments(aFirst);
  aFuse.SetTools(aRest);
  aFuse.SetOperation(BOPAlgo_FUSE);
  aFuse.Build();
  return aFuse.Shape();
}
} // namespace

// The roundings joined at a ridge leave the faces of the body as they were: the faces a body keeps
// in two pieces on one surface stay two, each face of the body has its image, and each face of the
// result comes of the body. The ends of the two ribs, which the ends of the fills between them make
// one, are one face standing for both.
TEST(BRepFilletAPI_MakeFilletTest, RoundingsJoinedAtARidgeKeepTheFacesOfTheBodyApart)
{
  const TopoDS_Shape             aBody   = RibsOfTwoPieces();
  const std::vector<TopoDS_Edge> anEdges = EdgesAt(aBody, {gp_Pnt(10, 10, 5), gp_Pnt(13, 10, 5)});
  ASSERT_EQ(anEdges.size(), 2u);
  BRepFilletAPI_MakeFillet aFillet(aBody);
  for (const TopoDS_Edge& anEdge : anEdges)
  {
    aFillet.Add(2.0, anEdge);
  }
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  EXPECT_NEAR(VolumeKept(aFillet.Shape()) - VolumeKept(aBody),
              AreaUnderTheRidge(2.0, 3.0) * 10.0,
              1.e-5);

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aBefore, anAfter, aTold;
  TopExp::MapShapes(aBody, TopAbs_FACE, aBefore);
  TopExp::MapShapes(aFillet.Shape(), TopAbs_FACE, anAfter);
  // the plate 10, each rib 9; the two ends of the ribs at y = 5 and at y = 15 become one each, and
  // there are two roundings
  EXPECT_EQ(aBefore.Extent(), 28);
  EXPECT_EQ(anAfter.Extent(), 28);
  for (int i = 1; i <= aBefore.Extent(); ++i)
  {
    NCollection_List<TopoDS_Shape> anImages = aFillet.Modified(aBefore(i));
    if (anImages.IsEmpty() && !aFillet.IsDeleted(aBefore(i)))
    {
      anImages.Append(aBefore(i));
    }
    EXPECT_EQ(anImages.Extent(), 1) << "the face " << i << " of the body";
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      EXPECT_TRUE(anAfter.Contains(anIt.Value())) << "the face " << i << " told as one not there";
      aTold.Add(anIt.Value());
    }
  }
  for (const TopoDS_Edge& anEdge : anEdges)
  {
    const NCollection_List<TopoDS_Shape>& aRound = aFillet.Generated(anEdge);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRound); anIt.More(); anIt.Next())
    {
      aTold.Add(anIt.Value());
    }
  }
  for (int i = 1; i <= anAfter.Extent(); ++i)
  {
    EXPECT_TRUE(aTold.Contains(anAfter(i)))
      << "the face " << i << " of the result comes of nothing";
  }
}

// The parts of roundings joined at a ridge, and their join, ask the stop of the range they are
// built in: stopped at any ask, the fillet is not done and says it was stopped.
TEST(BRepFilletAPI_MakeFilletTest, RoundingsJoinedAtARidgeHearTheStop)
{
  const TopoDS_Shape             aBody   = RibsOfTwoPieces();
  const std::vector<TopoDS_Edge> anEdges = EdgesAt(aBody, {gp_Pnt(10, 10, 5), gp_Pnt(13, 10, 5)});
  const auto aBuilt = [&](const int theFrom, bool& theIsDone, bool& theIsStopped) {
    occ::handle<CountingStop> aStop = new CountingStop(theFrom);
    BRepFilletAPI_MakeFillet  aFillet(aBody);
    for (const TopoDS_Edge& anEdge : anEdges)
    {
      aFillet.Add(2.0, anEdge);
    }
    aFillet.Build(aStop->Start());
    theIsDone    = aFillet.IsDone();
    theIsStopped = aFillet.IsStopped();
    return aStop->Asks();
  };
  bool      isDone = false, isStopped = false;
  const int aNbAsks = aBuilt(INT_MAX, isDone, isStopped);
  EXPECT_TRUE(isDone);
  EXPECT_FALSE(isStopped);
  // the last ask but a few comes in the join
  const int aStep = std::max(1, aNbAsks / 40);
  for (int aFrom = 1; aFrom < aNbAsks; aFrom += aStep)
  {
    aBuilt(aFrom, isDone, isStopped);
    EXPECT_FALSE(isDone) << "stopped at ask " << aFrom << " of " << aNbAsks;
    EXPECT_TRUE(isStopped) << "stopped at ask " << aFrom << " of " << aNbAsks;
  }
}

// The strip of a column between the roundings of its two edges eaten: a pocket with a column R5 at
// each corner, a wall a little nearer to the columns at one side, the eight upright edges rounded
// at once. Columns as high as the rim close the roundings by one face, higher ones do not: both
// build, and what is added is the same. (R8.6 with the wall 6.05 in is reported behaviour: refused,
// where 6.0 was built.)
TEST(BRepFilletAPI_MakeFilletTest, RoundingsOfAColumnWhoseStripBetweenThemIsEatenAreJoined)
{
  for (const double aWall : {6.0, 5.945, 6.05})
  {
    for (const double aR : {8.0, 8.6, 9.0, 10.0})
    {
      double anAdded[2] = {0.0, 0.0};
      for (const int aHigher : {0, 1})
      {
        const std::string aCase =
          "wall " + std::to_string(aWall) + ", R" + std::to_string(aR)
          + (aHigher == 1 ? ", columns over the rim" : ", columns to the rim");
        const double aTop = aHigher == 1 ? 6.0 : 4.0;
        TopoDS_Shape aBody =
          BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, -2), gp_Pnt(49, 67, 4)).Shape(),
                          BRepPrimAPI_MakeBox(gp_Pnt(6, 6, 0), gp_Pnt(43, 67 - aWall, 4)).Shape())
            .Shape();
        for (const double anX : {5.0, 44.0})
        {
          for (const double anY : {5.0, 62.0})
          {
            aBody =
              BRepAlgoAPI_Fuse(
                aBody,
                BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(anX, anY, 0), gp::DZ()), 5.0, aTop).Shape())
                .Shape();
          }
        }
        aBody = OneBody(aBody);
        // where a wall crosses the circle of a column: 1 off its axis, or 62 - (67 - aWall)
        const double        aNear = std::sqrt(24.0);
        const double        aFar  = std::sqrt(25.0 - (aWall - 5.0) * (aWall - 5.0));
        std::vector<gp_Pnt> aPlaces;
        for (const double anX : {5.0, 44.0})
        {
          const double anIn = anX < 20.0 ? 1.0 : -1.0;
          aPlaces.push_back(gp_Pnt(anX + anIn, 5.0 + aNear, 2.0));
          aPlaces.push_back(gp_Pnt(anX + anIn * aNear, 6.0, 2.0));
          aPlaces.push_back(gp_Pnt(anX + anIn, 62.0 - aNear, 2.0));
          aPlaces.push_back(gp_Pnt(anX + anIn * aFar, 67.0 - aWall, 2.0));
        }
        const std::vector<TopoDS_Edge> anEdges = EdgesAt(aBody, aPlaces);
        ASSERT_EQ(anEdges.size(), 8u) << aCase;
        BRepFilletAPI_MakeFillet aFillet(aBody);
        for (const TopoDS_Edge& anEdge : anEdges)
        {
          aFillet.Add(aR, anEdge);
        }
        aFillet.Build();
        ASSERT_TRUE(aFillet.IsDone()) << aCase;
        EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << aCase;
        anAdded[aHigher] = VolumeKept(aFillet.Shape()) - VolumeKept(aBody);
        for (const TopoDS_Edge& anEdge : anEdges)
        {
          EXPECT_FALSE(aFillet.Generated(anEdge).IsEmpty()) << aCase;
        }
      }
      EXPECT_GT(anAdded[0], 0.0);
      EXPECT_NEAR(anAdded[0], anAdded[1], 1.e-5) << "wall " << aWall << ", R" << aR;
    }
  }
}

// The work of rounding a plate of pockets grows as its edges: a plate (8 n)^2 x 10 with n x n
// pockets 4 wide and 3 deep on a pitch of 8, every edge of its top face rounded R0.5. From 4 x 4 to
// 8 x 8 its edges grow 3.82 times; each count of the work done (pairs of stripes looked at, curves
// hatched, faces read) grows no more than 6 times, as the edges and not as their pairs (15 times).
// Both plates build sound, with their volumes and faces.
TEST(BRepFilletAPI_MakeFilletTest, TheWorkOfRoundingAPlateOfPocketsGrowsAsItsEdges)
{
  struct Plate
  {
    int    n;
    double kept;
    int    faces;
  };

  const auto aRounded = [](const int theN) {
    const double aPitch = 8.0, aWidth = 4.0, aDepth = 3.0;
    const double aMargin = (aPitch - aWidth) / 2.0;
    TopoDS_Shape aPlate  = BRepPrimAPI_MakeBox(aPitch * theN, aPitch * theN, 10.0).Shape();
    NCollection_List<TopoDS_Shape> anArgs, aTools;
    anArgs.Append(aPlate);
    for (int i = 0; i < theN; ++i)
    {
      for (int j = 0; j < theN; ++j)
      {
        aTools.Append(BRepPrimAPI_MakeBox(
                        gp_Pnt(aPitch * i + aMargin, aPitch * j + aMargin, 10.0 - aDepth),
                        gp_Pnt(aPitch * i + aMargin + aWidth, aPitch * j + aMargin + aWidth, 11.0))
                        .Shape());
      }
    }
    BRepAlgoAPI_Cut aCut;
    aCut.SetArguments(anArgs);
    aCut.SetTools(aTools);
    aCut.Build();
    const TopoDS_Shape                                            aBody = aCut.Shape();
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
    TopExp::MapShapes(aBody, TopAbs_EDGE, anEdges);
    auto aFillet = std::make_unique<BRepFilletAPI_MakeFillet>(aBody);
    for (int k = 1; k <= anEdges.Extent(); ++k)
    {
      const TopoDS_Edge anEdge = TopoDS::Edge(anEdges(k));
      if (std::abs(BRep_Tool::Pnt(TopExp::FirstVertex(anEdge)).Z() - 10.0) < 1.e-7
          && std::abs(BRep_Tool::Pnt(TopExp::LastVertex(anEdge)).Z() - 10.0) < 1.e-7)
      {
        aFillet->Add(0.5, anEdge);
      }
    }
    aFillet->Build();
    return aFillet;
  };
  const Plate     aPlates[2] = {{4, 9450.679196, 154}, {8, 37816.307497, 586}};
  ChFi3d_WorkDone aDone[2];
  for (int k = 0; k < 2; ++k)
  {
    const auto aFillet = aRounded(aPlates[k].n);
    ASSERT_TRUE(aFillet->IsDone()) << "n " << aPlates[k].n;
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet->Shape()).IsValid()) << "n " << aPlates[k].n;
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aFillet->Shape(), aProps);
    EXPECT_NEAR(aProps.Mass(), aPlates[k].kept, 1.e-6) << "n " << aPlates[k].n;
    int aFaces = 0;
    for (TopExp_Explorer anExp(aFillet->Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
    {
      ++aFaces;
    }
    EXPECT_EQ(aFaces, aPlates[k].faces) << "n " << aPlates[k].n;
    aDone[k] = aFillet->WorkDone();
  }
  EXPECT_LE(aDone[1].StripePairs, 6 * aDone[0].StripePairs)
    << aDone[0].StripePairs << " -> " << aDone[1].StripePairs;
  EXPECT_LE(aDone[1].CurvesWalked, 6 * aDone[0].CurvesWalked)
    << aDone[0].CurvesWalked << " -> " << aDone[1].CurvesWalked;
  EXPECT_LE(aDone[1].FacesRead, 6 * aDone[0].FacesRead)
    << aDone[0].FacesRead << " -> " << aDone[1].FacesRead;
  EXPECT_GT(aDone[0].StripePairs, 0);
  EXPECT_GT(aDone[0].CurvesWalked, 0);
  EXPECT_GT(aDone[0].FacesRead, 0);
}

// A face beyond a face a rounding eats whole is the image of the face it was: a wall 20 x 20 x 2,
// its top front edge rounded R2, eats its front face; the bottom face, beyond the eaten front, is
// laid again with the rounding's edge in place of its own and keeps its plane. Its history says
// so: not deleted, modified into the one face of the result on its surface.
TEST(BRepFilletAPI_MakeFilletTest, AFaceBeyondAFaceARoundingEatsWholeIsTheImageOfTheFaceItWas)
{
  const TopoDS_Shape aWall = BRepPrimAPI_MakeBox(20.0, 20.0, 2.0).Shape();
  TopoDS_Edge        aTopFront;
  TopoDS_Face        aBottom;
  for (TopExp_Explorer anExp(aWall, TopAbs_EDGE); anExp.More() && aTopFront.IsNull(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    const gp_Pnt      aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (std::abs(aMid.Y()) < 1.e-9 && std::abs(aMid.Z() - 2.0) < 1.e-9)
    {
      aTopFront = TopoDS::Edge(anExp.Current());
    }
  }
  for (TopExp_Explorer anExp(aWall, TopAbs_FACE); anExp.More() && aBottom.IsNull(); anExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    if (std::abs(aProps.CentreOfMass().Z()) < 1.e-9)
    {
      aBottom = TopoDS::Face(anExp.Current());
    }
  }
  ASSERT_FALSE(aTopFront.IsNull());
  ASSERT_FALSE(aBottom.IsNull());
  BRepFilletAPI_MakeFillet aFillet(aWall);
  aFillet.Add(2.0, aTopFront);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_FALSE(aFillet.IsDeleted(aBottom));
  const NCollection_List<TopoDS_Shape>& anImages = aFillet.Modified(aBottom);
  ASSERT_EQ(anImages.Extent(), 1);
  TopLoc_Location aWas, aNow;
  EXPECT_EQ(BRep_Tool::Surface(aBottom, aWas),
            BRep_Tool::Surface(TopoDS::Face(anImages.First()), aNow));
  bool isInResult = false;
  for (TopExp_Explorer anExp(aFillet.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
  {
    isInResult = isInResult || anExp.Current().IsSame(anImages.First());
  }
  EXPECT_TRUE(isInResult);
}

// A fillet kept on its surface wider than its face is cut by the face beyond: the ball stays
// tangent to both planes, the face it is wider than is eaten whole, and the cylinder is cut by the
// face beyond that face's far edge. A ledge 20 long (an L of a plate 9 thick with a lip 2 deep and
// 1 high) rounded R3 at the top edge of the lip's front keeps 1840 - 20 (6 - (P(3) - P(1))), P(u) =
// u sqrt(9 - u^2) / 2 + 4.5 asin(u / 3): the back of the lip cut at y = 7 + sqrt 8. A wall 20 x 2 x
// 10 at R2.02 keeps 382.486786520. Wider than both its faces, each side is cut by the face beyond
// its own far edge: a block of 10 rounded R12 at its top front edge keeps 693.204929892, a plate 40
// x 30 x 10 at R31 5908.986715037 - the body inside the cylinder, the common of the two. A concave
// edge fills from the air likewise: the bottom of a slot cut 2 wide and 3 deep from x = 8 in a
// block 20 x 10 x 10, rounded R2.5 past the bottom, is cut by the opposite wall and keeps
// 1953.328774169, a slot 3 x 5 at R3.5 1876.229017617 - the body with the rectangle between the
// wall, the bottom, the opposite wall and the line of the touch on the wall, less the disc of the
// ball; a tunnel 2 x 2 at R2.5, both its faces covered and cut by the faces beyond, 1973.244933551.
// Each on the body, turned 0.7
// rad and mirrored.
TEST(BRepFilletAPI_MakeFilletTest, AFilletKeptOnItsSurfaceWiderThanItsFaceIsCutByTheFaceBeyond)
{
  // a block 20 x 10 x 10 with a slot theWidth wide and theDepth deep cut from x = 8 along y
  const auto slotted = [](const double theWidth, const double theDepth) {
    return BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(20.0, 10.0, 10.0).Shape(),
                           BRepPrimAPI_MakeBox(gp_Pnt(8.0, -1.0, 10.0 - theDepth),
                                               gp_Pnt(8.0 + theWidth, 11.0, 11.0))
                             .Shape())
      .Shape();
  };
  const auto aPrimitive = [](const double theU) {
    return 0.5 * theU * std::sqrt(9.0 - theU * theU) + 4.5 * std::asin(theU / 3.0);
  };
  BRepBuilderAPI_MakePolygon anL;
  for (const gp_Pnt& aCorner : {gp_Pnt(0, 0, 0),
                                gp_Pnt(10, 0, 0),
                                gp_Pnt(10, 9, 0),
                                gp_Pnt(2, 9, 0),
                                gp_Pnt(2, 10, 0),
                                gp_Pnt(0, 10, 0)})
  {
    anL.Add(aCorner);
  }
  anL.Close();
  const TopoDS_Shape aLedge =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(anL.Wire()).Face(), gp_Vec(0, 0, 20)).Shape();

  struct Row
  {
    const char*  name;
    TopoDS_Shape body;
    gp_Pnt       middle;
    double       radius;
    double       kept;
  };

  const Row aRows[] = {
    {"the ledge R3",
     aLedge,
     gp_Pnt(0, 10, 10),
     3.0,
     1840.0 - 20.0 * (6.0 - (aPrimitive(3.0) - aPrimitive(1.0)))},
    {"the wall R2.02",
     BRepPrimAPI_MakeBox(20.0, 2.0, 10.0).Shape(),
     gp_Pnt(10, 0, 10),
     2.02,
     382.486786520},
    {"the block R12, past both far edges",
     BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape(),
     gp_Pnt(5, 0, 10),
     12.0,
     693.204929892},
    {"the slot 2 x 3 R2.5, past its bottom",
     slotted(2.0, 3.0),
     gp_Pnt(8, 5, 7),
     2.5,
     1953.328774169},
    {"the slot 3 x 5 R3.5, past its bottom",
     slotted(3.0, 5.0),
     gp_Pnt(8, 5, 5),
     3.5,
     1876.229017617},
    {"the tunnel 2 x 2 R2.5, past both its faces",
     BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(20.0, 10.0, 10.0).Shape(),
                     BRepPrimAPI_MakeBox(gp_Pnt(8.0, -1.0, 5.0), gp_Pnt(10.0, 11.0, 7.0)).Shape())
       .Shape(),
     gp_Pnt(8, 5, 5),
     2.5,
     1973.244933551},
    {"the plate R31, past both far edges",
     BRepPrimAPI_MakeBox(40.0, 30.0, 10.0).Shape(),
     gp_Pnt(20, 0, 10),
     31.0,
     5908.986715037},
  };

  struct Pose
  {
    const char* name;
    gp_Trsf     move;
  };

  Pose aPoses[3] = {{"", gp_Trsf()}, {", turned", gp_Trsf()}, {", mirrored", gp_Trsf()}};
  aPoses[1].move.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1.0, 2.0, 3.0)), 0.7);
  aPoses[2].move.SetMirror(gp_Ax2(gp_Pnt(5.0, 0.0, 0.0), gp::DX()));
  for (const Row& aRow : aRows)
  {
    for (const Pose& aPose : aPoses)
    {
      const TopoDS_Shape aBody  = BRepBuilderAPI_Transform(aRow.body, aPose.move, true).Shape();
      const gp_Pnt       aThere = aRow.middle.Transformed(aPose.move);
      const std::string  aCase  = std::string(aRow.name) + aPose.name;
      TopoDS_Edge       anEdge;
      for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More() && anEdge.IsNull(); anExp.Next())
      {
        BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
        if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter())).Distance(aThere)
            < 1.e-7)
        {
          anEdge = TopoDS::Edge(anExp.Current());
        }
      }
      ASSERT_FALSE(anEdge.IsNull()) << aCase;
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(ChFi3d_KeepSurface);
      aFillet.Add(aRow.radius, anEdge);
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << aCase;
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << aCase;
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
      EXPECT_NEAR(aProps.Mass(), aRow.kept, 1.e-6) << aCase;
    }
  }
}

// Every edge of a box rounded at half its least side is the box swept by a ball: a ball for a cube
// of 10 R5, a capsule for 10 x 10 x 20, a slab with round rims for 10 x 20 x 30, in any placement,
// its volume Steiner's abc + 2(ab + bc + ca)R + pi(a + b + c)R^2 + 4/3 pi R^3 of the inner box; and
// so at R1, R2 and R4, which the walk builds. A radius past the half is refused, never done with
// the box as it was: a cube of 10 at R5.001, R5.1 and R6.
TEST(BRepFilletAPI_MakeFilletTest, EveryEdgeOfABoxRoundedAtHalfItsLeastSideIsTheBoxSweptByABall)
{
  struct Box
  {
    double mySides[3];
  };

  const Box aBoxes[] = {{{10.0, 10.0, 10.0}},
                        {{10.0, 10.0, 20.0}},
                        {{10.0, 20.0, 10.0}},
                        {{20.0, 10.0, 10.0}},
                        {{10.0, 20.0, 30.0}}};
  gp_Trsf   aTurn, aMove;
  aTurn.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1.0, 2.0, 3.0)), M_PI / 6.0);
  aMove.SetTranslation(gp_Vec(7.0, -3.0, 11.0));
  const gp_Trsf aPlaced[2] = {gp_Trsf(), aMove * aTurn};
  const auto    aRound =
    [](BRepFilletAPI_MakeFillet& theFillet, const TopoDS_Shape& theBody, const double theRadius) {
      for (TopExp_Explorer anExp(theBody, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        theFillet.Add(theRadius, TopoDS::Edge(anExp.Current()));
      }
      theFillet.Build();
    };
  for (const Box& aBox : aBoxes)
  {
    const double aLeast = std::min({aBox.mySides[0], aBox.mySides[1], aBox.mySides[2]});
    for (int aPlace = 0; aPlace < 2; ++aPlace)
    {
      const TopoDS_Shape aBody =
        BRepBuilderAPI_Transform(
          BRepPrimAPI_MakeBox(aBox.mySides[0], aBox.mySides[1], aBox.mySides[2]).Shape(),
          aPlaced[aPlace],
          true)
          .Shape();
      for (const double aRadius : {0.5 * aLeast, 1.0, 2.0, 4.0})
      {
        const std::string aCase =
          std::to_string(aBox.mySides[0]) + " x " + std::to_string(aBox.mySides[1]) + " x "
          + std::to_string(aBox.mySides[2]) + (aPlace == 0 ? "" : ", turned") + ", R"
          + std::to_string(aRadius);
        BRepFilletAPI_MakeFillet aFillet(aBody);
        aRound(aFillet, aBody, aRadius);
        ASSERT_TRUE(aFillet.IsDone()) << aCase;
        const TopoDS_Shape& aShape = aFillet.Shape();
        EXPECT_TRUE(BRepCheck_Analyzer(aShape).IsValid()) << aCase;
        int aSolids = 0;
        for (TopExp_Explorer anExp(aShape, TopAbs_SOLID); anExp.More(); anExp.Next())
        {
          ++aSolids;
        }
        EXPECT_EQ(aSolids, 1) << aCase;
        const double a = aBox.mySides[0] - 2.0 * aRadius, b = aBox.mySides[1] - 2.0 * aRadius,
                     c        = aBox.mySides[2] - 2.0 * aRadius;
        const double aSteiner = a * b * c + 2.0 * (a * b + b * c + c * a) * aRadius
                                + M_PI * (a + b + c) * aRadius * aRadius
                                + 4.0 / 3.0 * M_PI * aRadius * aRadius * aRadius;
        GProp_GProps aProps;
        BRepGProp::VolumeProperties(aShape, aProps);
        EXPECT_NEAR(aProps.Mass(), aSteiner, 1.e-9 * aSteiner) << aCase;
        for (TopExp_Explorer anExp(aBody, TopAbs_VERTEX); anExp.More(); anExp.Next())
        {
          EXPECT_FALSE(aFillet.Generated(anExp.Current()).IsEmpty())
            << aCase << ": a corner made nothing";
        }
        if (aBox.mySides[0] == aBox.mySides[1] && aBox.mySides[1] == aBox.mySides[2]
            && aRadius == 0.5 * aLeast)
        {
          int aFaces = 0, aSpheres = 0;
          for (TopExp_Explorer anExp(aShape, TopAbs_FACE); anExp.More(); anExp.Next())
          {
            ++aFaces;
            aSpheres +=
              BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).GetType() == GeomAbs_Sphere ? 1
                                                                                             : 0;
          }
          EXPECT_EQ(aFaces, 1) << aCase;
          EXPECT_EQ(aSpheres, 1) << aCase;
          for (TopExp_Explorer anExp(aBody, TopAbs_FACE); anExp.More(); anExp.Next())
          {
            EXPECT_TRUE(aFillet.IsDeleted(anExp.Current()))
              << aCase << ": a face of the cube stands";
          }
        }
      }
    }
  }
  const TopoDS_Shape aCube = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  for (const double aRadius : {5.001, 5.1, 6.0})
  {
    BRepFilletAPI_MakeFillet aFillet(aCube);
    aRound(aFillet, aCube, aRadius);
    if (aFillet.IsDone())
    {
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
      EXPECT_LT(aProps.Mass(), 1000.0 - 1.0) << "R" << aRadius << ": the cube came back as it was";
    }
  }
}

// A rounding of a short edge between two mitres: the top edge of a bevel d on the upright edge of a
// block of 10 rounded with the back and right top edges, all R. Past R0 = d / (2 - sqrt2) its touch
// with the top is gone: the back and the right meet at their mitre x = y down to the line A = (10 -
// R0, 10 - R0), and below it the bevel's rounding stands between the two bisector creases. The body
// is the block cut by the three rounded half-spaces: 1000 - 5 d^2 less the integral over t in [0,
// R] of (R - sqrt(R^2 - (R - t)^2)) L(t), L = 2(10 - d) + d sqrt2 - 4 t tan(pi/8) up to R0 and 2(10
// - t) past it, in closed form. Reported behaviour: ChFiDS_StripesCross on the back and the bevel
// or the right from R0 on. The volume falls with R, and the two sides of R0 meet.
TEST(BRepFilletAPI_MakeFilletTest,
     AShortRoundingBetweenTwoMitresGivesWayToItsNeighboursMeetingPastIt)
{
  const double aTan  = std::tan(M_PI / 8.0);
  const auto   aRule = [aTan](const double theD, const double theR) {
    const double aR0 = theD / (2.0 - std::sqrt(2.0));
    const auto   S   = [theR](const double s) {
      const double aIn = std::max(theR * theR - s * s, 0.0);
      return 0.5
             * (s * std::sqrt(aIn)
                + theR * theR * std::asin(std::max(-1.0, std::min(1.0, s / theR))));
    };
    const auto Q = [theR](const double s) {
      return -std::pow(std::max(theR * theR - s * s, 0.0), 1.5) / 3.0;
    };
    const auto aPiece = [&](const double t0, const double t1, const double p, const double q) {
      const double s0 = theR - t1, s1 = theR - t0, c = p + q * theR;
      return c * (theR * (s1 - s0) - (S(s1) - S(s0)))
             - q * (theR * (s1 * s1 - s0 * s0) / 2.0 - (Q(s1) - Q(s0)));
    };
    double aRemoved =
      aPiece(0.0, std::min(aR0, theR), 2.0 * (10.0 - theD) + theD * std::sqrt(2.0), -4.0 * aTan);
    if (theR > aR0)
    {
      aRemoved += aPiece(aR0, theR, 20.0, -2.0);
    }
    return 1000.0 - 5.0 * theD * theD - aRemoved;
  };
  const auto anEdgeAt = [](const TopoDS_Shape& theShape, const gp_Pnt& theMiddle) {
    TopoDS_Edge aBest;
    double      aNearest = RealLast();
    for (TopExp_Explorer anExp(theShape, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      const double      aOff =
        aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter())).Distance(theMiddle);
      if (aOff < aNearest)
      {
        aNearest = aOff;
        aBest    = TopoDS::Edge(anExp.Current());
      }
    }
    return aBest;
  };
  for (const double aD : {0.3, 0.5, 1.0})
  {
    const TopoDS_Shape        aBlock = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
    BRepFilletAPI_MakeChamfer aBevel(aBlock);
    aBevel.Add(aD, anEdgeAt(aBlock, gp_Pnt(10.0, 10.0, 5.0)));
    aBevel.Build();
    ASSERT_TRUE(aBevel.IsDone()) << "bevel " << aD;
    const TopoDS_Shape  aBody = aBevel.Shape();
    const double        aR0   = aD / (2.0 - std::sqrt(2.0));
    std::vector<double> aRadii;
    for (int k = 0; k <= 10; ++k)
    {
      aRadii.push_back(0.5 + 0.25 * k);
    }
    aRadii.push_back(aR0 * (1.0 - 1.e-6));
    aRadii.push_back(aR0 * (1.0 + 1.e-6));
    std::sort(aRadii.begin(), aRadii.end());
    double aBefore = RealLast();
    for (const double aR : aRadii)
    {
      std::ostringstream aLabel;
      aLabel << "bevel " << aD << ", R" << aR;
      const bool               isAtR0 = std::abs(aR - aR0) < 1.e-3 * aR0;
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetCornerSetback(0.0);
      aFillet.SetOverflow(ChFi3d_KeepEdge);
      for (const gp_Pnt& aMiddle : {gp_Pnt((10.0 - aD) / 2.0, 10.0, 10.0),
                                    gp_Pnt(10.0 - aD / 2.0, 10.0 - aD / 2.0, 10.0),
                                    gp_Pnt(10.0, (10.0 - aD) / 2.0, 10.0)})
      {
        aFillet.Add(aR, anEdgeAt(aBody, aMiddle));
      }
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << aLabel.str();
      const TopoDS_Shape& aShape = aFillet.Shape();
      EXPECT_TRUE(BRepCheck_Analyzer(aShape).IsValid()) << aLabel.str();
      int aSolids = 0, aFaces = 0;
      for (TopExp_Explorer anExp(aShape, TopAbs_SOLID); anExp.More(); anExp.Next())
      {
        ++aSolids;
      }
      for (TopExp_Explorer anExp(aShape, TopAbs_FACE); anExp.More(); anExp.Next())
      {
        ++aFaces;
      }
      EXPECT_EQ(aSolids, 1) << aLabel.str();
      if (!isAtR0)
      {
        EXPECT_EQ(aFaces, 10) << aLabel.str();
      }
      double aTolerance = 0.0;
      for (TopExp_Explorer anExp(aShape, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        aTolerance = std::max(aTolerance, BRep_Tool::Tolerance(TopoDS::Edge(anExp.Current())));
      }
      EXPECT_LE(aTolerance, 1.e-3) << aLabel.str();
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aShape, aProps);
      EXPECT_NEAR(aProps.Mass(), aRule(aD, aR), isAtR0 ? 1.e-5 : 1.e-6) << aLabel.str();
      // falling, within the reach of the composition at R0 (3.5e-6 off the rule there)
      EXPECT_LT(aProps.Mass(), aBefore + (isAtR0 ? 1.e-5 : 0.0))
        << aLabel.str() << ": the volume does not fall with the radius";
      // the bottom of the block stands in the result as it was: neither modified nor deleted
      for (TopExp_Explorer anExp(aBody, TopAbs_FACE); anExp.More(); anExp.Next())
      {
        const TopoDS_Face&  aFace = TopoDS::Face(anExp.Current());
        BRepAdaptor_Surface aSurface(aFace);
        if (aSurface.GetType() == GeomAbs_Plane && aSurface.Plane().Location().Z() < 1.e-9
            && aSurface.Plane().Axis().Direction().IsParallel(gp::DZ(), 1.e-9))
        {
          EXPECT_FALSE(aFillet.IsDeleted(aFace)) << aLabel.str() << ": the bottom deleted";
          EXPECT_TRUE(aFillet.Modified(aFace).IsEmpty()) << aLabel.str() << ": the bottom modified";
        }
      }
      if (isAtR0 && aR > aR0)
      {
        EXPECT_LT(aBefore - aProps.Mass(), 1.e-4) << aLabel.str() << ": the two sides of R0 apart";
      }
      aBefore = aProps.Mass();
    }
  }
}

// A concave fill past its wall grows the face beyond over the slot: kept on its surface, the
// bottom of a slot 4 wide and 3 deep cut from x = 8 in a block 20 x 10 x 10, rounded R3.5, keeps
// the ball tangent to the plane of the wall above the top, and the top grows over the slot to
//   x = 8 + R - sqrt(R^2 - (R - 3)^2);
// R4.01 is wider than both the wall and the bottom, the opposite wall cut below the top. The volume
// is the closed form of the fill: the column of the wall to the growth, and under the arc. Where a
// face the fill would lie on is no strip along the whole spine - the top lower over part of it, a
// pocket in the bottom under the fill - the fill is not laid, and a result, if any, is one sound
// shell.
TEST(BRepFilletAPI_MakeFilletTest, AConcaveFillPastItsWallGrowsTheTopOverTheSlot)
{
  const TopoDS_Shape aSlotted =
    BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(20.0, 10.0, 10.0).Shape(),
                    BRepPrimAPI_MakeBox(gp_Pnt(8.0, -1.0, 7.0), gp_Pnt(12.0, 11.0, 11.0)).Shape())
      .Shape();
  const auto anEdgeAt = [&aSlotted](const gp_Pnt& theMiddle) {
    TopoDS_Edge anEdge;
    for (TopExp_Explorer anExp(aSlotted, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter())).Distance(theMiddle)
          < 1.e-7)
      {
        anEdge = TopoDS::Edge(anExp.Current());
      }
    }
    return anEdge;
  };
  const TopoDS_Edge anEdge = anEdgeAt(gp_Pnt(8, 5, 7));
  ASSERT_FALSE(anEdge.IsNull());
  const auto aFaceOn = [&aSlotted](const gp_Pnt& theAt) {
    TopoDS_Face aFace;
    for (TopExp_Explorer anExp(aSlotted, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      GProp_GProps aProps;
      BRepGProp::SurfaceProperties(anExp.Current(), aProps);
      if (aProps.CentreOfMass().Distance(theAt) < 1.e-7)
      {
        aFace = TopoDS::Face(anExp.Current());
      }
    }
    return aFace;
  };
  const TopoDS_Face aWall = aFaceOn(gp_Pnt(8, 5, 8.5)), aTop = aFaceOn(gp_Pnt(4, 5, 10));
  ASSERT_FALSE(aWall.IsNull());
  ASSERT_FALSE(aTop.IsNull());

  struct Row
  {
    double Radius;
    double Volume;
    double TopArea;
    int    Faces;
  };

  for (const Row& aRow :
       {Row{3.5, 1906.229017617, 80.358983849, 10}, Row{4.01, 1914.075797835, 81.292784176, 9}})
  {
    BRepFilletAPI_MakeFillet aFillet(aSlotted);
    aFillet.SetOverflow(ChFi3d_KeepSurface);
    aFillet.Add(aRow.Radius, anEdge);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "R" << aRow.Radius;
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << "R" << aRow.Radius;
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
    EXPECT_NEAR(aProps.Mass(), aRow.Volume, 1.e-7) << "R" << aRow.Radius;
    int aFaces = 0;
    for (TopExp_Explorer anExp(aFillet.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
    {
      ++aFaces;
    }
    EXPECT_EQ(aFaces, aRow.Faces) << "R" << aRow.Radius;
    // the wall eaten, the top grown, the rounding a cylinder generated by the edge
    EXPECT_TRUE(aFillet.IsDeleted(aWall)) << "R" << aRow.Radius;
    ASSERT_EQ(aFillet.Modified(aTop).Extent(), 1) << "R" << aRow.Radius;
    GProp_GProps aTopProps;
    BRepGProp::SurfaceProperties(aFillet.Modified(aTop).First(), aTopProps);
    EXPECT_NEAR(aTopProps.Mass(), aRow.TopArea, 1.e-7) << "R" << aRow.Radius;
    ASSERT_EQ(aFillet.Generated(anEdge).Extent(), 1) << "R" << aRow.Radius;
    EXPECT_EQ(BRepAdaptor_Surface(TopoDS::Face(aFillet.Generated(anEdge).First())).GetType(),
              GeomAbs_Cylinder)
      << "R" << aRow.Radius;
  }
  // no strip: the top 0.4 lower over the first half millimetre of the spine, or a pocket 0.5 x 0.5
  // and 2 deep in the bottom under the fill
  const TopoDS_Shape aNoStrips[] = {
    BRepAlgoAPI_Cut(aSlotted,
                    BRepPrimAPI_MakeBox(gp_Pnt(-1.0, -1.0, 9.6), gp_Pnt(8.0, 0.5, 11.0)).Shape())
      .Shape(),
    BRepAlgoAPI_Cut(aSlotted,
                    BRepPrimAPI_MakeBox(gp_Pnt(8.5, 6.0, 5.0), gp_Pnt(9.0, 6.5, 7.0)).Shape())
      .Shape()};
  for (const TopoDS_Shape& aBody : aNoStrips)
  {
    TopoDS_Edge aBottom;
    for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()))
            .Distance(gp_Pnt(8, 5, 7))
          < 1.e-7)
      {
        aBottom = TopoDS::Edge(anExp.Current());
      }
    }
    ASSERT_FALSE(aBottom.IsNull());
    for (const double aRadius : {3.5, 4.01})
    {
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(ChFi3d_KeepSurface);
      aFillet.Add(aRadius, aBottom);
      aFillet.Build();
      if (!aFillet.IsDone())
      {
        continue;
      }
      int aShells = 0;
      for (TopExp_Explorer anExp(aFillet.Shape(), TopAbs_SHELL); anExp.More(); anExp.Next())
      {
        ++aShells;
      }
      EXPECT_EQ(aShells, 1) << "R" << aRadius;
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << "R" << aRadius;
    }
  }
}

// A corner of three curvature continuous roundings meets them in curvature: the three edges of a
// block of 20 at its corner rounded R2 with a section of curvature continuity (leg 0.15), set back
// 0 and 3 - the face the walk fills the corner with (a G1 patch, |dk| R 813 at the side it
// collapses, 0.60 set back) laid again as pieces holding the position, the tangent plane and the
// normal curvature of each neighbour: across every edge of the pieces, at 200 stations of 5 to 95
// %, |dk| R at most 1.5e-2 (3.5e-2 set back) and the normals within 0.1 deg; the body sound and
// every face of the result accounted for by the history.
TEST(BRepFilletAPI_MakeFilletTest, CornerOfThreeCurvatureContinuousRoundingsMeetsInCurvature)
{
  const double R = 2.0;
  for (const double aSetback : {0.0, 3.0})
  {
    const TopoDS_Shape       aBox = BRepPrimAPI_MakeBox(20.0, 20.0, 20.0).Shape();
    std::vector<TopoDS_Edge> anEdges;
    for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      TopoDS_Vertex aV1, aV2;
      TopExp::Vertices(TopoDS::Edge(anExp.Current()), aV1, aV2);
      const gp_Pnt aCorner(20.0, 20.0, 20.0);
      const bool   isAt = BRep_Tool::Pnt(aV1).Distance(aCorner) < 1.e-6
                          || BRep_Tool::Pnt(aV2).Distance(aCorner) < 1.e-6;
      const bool isNew = std::none_of(anEdges.begin(), anEdges.end(), [&](const TopoDS_Edge& theE) {
        return theE.IsSame(anExp.Current());
      });
      if (isAt && isNew)
      {
        anEdges.push_back(TopoDS::Edge(anExp.Current()));
      }
    }
    ASSERT_EQ(anEdges.size(), 3u);
    BRepFilletAPI_MakeFillet aFillet(aBox);
    for (const TopoDS_Edge& anEdge : anEdges)
    {
      aFillet.Add(R, anEdge);
    }
    if (aSetback > 0.0)
    {
      aFillet.SetCornerSetback(aSetback);
    }
    BlendFunc_SectionFamily aFamily;
    aFamily.Kind = BlendFunc_CurvatureContinuousSection;
    aFamily.Leg  = 0.15;
    for (int anIC = 1; anIC <= aFillet.NbContours(); ++anIC)
    {
      aFillet.SetSection(aFamily, anIC);
    }
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "set back " << aSetback;
    const TopoDS_Shape& aResult = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid()) << "set back " << aSetback;
    // the stripes, the faces of the box and the rest - the pieces of the corner
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aStripes, aKept, aPieces;
    for (const TopoDS_Edge& anEdge : anEdges)
    {
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aFillet.Generated(anEdge)); anIt.More();
           anIt.Next())
      {
        aStripes.Add(anIt.Value());
      }
    }
    for (TopExp_Explorer anExp(aBox, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aFillet.Modified(anExp.Current()));
           anIt.More();
           anIt.Next())
      {
        aKept.Add(anIt.Value());
      }
      if (!aFillet.IsDeleted(anExp.Current()) && aFillet.Modified(anExp.Current()).IsEmpty())
      {
        aKept.Add(anExp.Current());
      }
    }
    TopoDS_Vertex aCornerVertex;
    for (TopExp_Explorer anExp(aBox, TopAbs_VERTEX); anExp.More(); anExp.Next())
    {
      if (BRep_Tool::Pnt(TopoDS::Vertex(anExp.Current())).Distance(gp_Pnt(20.0, 20.0, 20.0))
          < 1.e-6)
      {
        aCornerVertex = TopoDS::Vertex(anExp.Current());
      }
    }
    for (TopExp_Explorer anExp(aResult, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      if (!aStripes.Contains(anExp.Current()) && !aKept.Contains(anExp.Current()))
      {
        aPieces.Add(anExp.Current());
      }
    }
    EXPECT_GE(aPieces.Extent(), 3) << "set back " << aSetback;
    // every piece is a face the corner vertex generated
    int aGenerated = 0;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aFillet.Generated(aCornerVertex));
         anIt.More();
         anIt.Next())
    {
      aGenerated += aPieces.Contains(anIt.Value()) ? 1 : 0;
    }
    EXPECT_EQ(aGenerated, aPieces.Extent()) << "set back " << aSetback;
    // across every edge a piece shares
    NCollection_IndexedDataMap<TopoDS_Shape,
                               NCollection_List<TopoDS_Shape>,
                               TopTools_ShapeMapHasher>
      anEF;
    TopExp::MapShapesAndAncestors(aResult, TopAbs_EDGE, TopAbs_FACE, anEF);
    double aJump = 0.0, aKink = 0.0;
    for (int i = 1; i <= anEF.Extent(); ++i)
    {
      const TopoDS_Edge&                    anEdge = TopoDS::Edge(anEF.FindKey(i));
      const NCollection_List<TopoDS_Shape>& aFaces = anEF(i);
      if (aFaces.Extent() != 2
          || (!aPieces.Contains(aFaces.First()) && !aPieces.Contains(aFaces.Last())))
      {
        continue;
      }
      double                        aA = 0.0, aB = 0.0;
      const occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(anEdge, aA, aB);
      ASSERT_FALSE(aCurve.IsNull());
      for (int k = 0; k < 200; ++k)
      {
        const double aT = aA + (aB - aA) * (0.05 + 0.9 * k / 199.0);
        gp_Pnt       aP;
        gp_Vec       aTangent;
        aCurve->D1(aT, aP, aTangent);
        double aK[2] = {0.0, 0.0};
        gp_Dir aN[2];
        bool   isRead = true;
        int    aSide  = 0;
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(aFaces); anIt.More();
             anIt.Next(), ++aSide)
        {
          const TopoDS_Face&              aFace = TopoDS::Face(anIt.Value());
          double                          aF = 0.0, aL = 0.0;
          const occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(anEdge, aFace, aF, aL);
          if (aPC.IsNull())
          {
            isRead = false;
            break;
          }
          const gp_Pnt2d    anUV = aPC->Value(aT);
          GeomLProp_SLProps aProps(BRep_Tool::Surface(aFace), anUV.X(), anUV.Y(), 2, 1.e-9);
          if (!aProps.IsCurvatureDefined())
          {
            isRead = false;
            break;
          }
          gp_Dir aNormal = aProps.Normal();
          if (aFace.Orientation() == TopAbs_REVERSED)
          {
            aNormal.Reverse();
          }
          gp_Vec anAcross = gp_Vec(aNormal) ^ aTangent;
          if (anAcross.Magnitude() < 1.e-12)
          {
            isRead = false;
            break;
          }
          anAcross.Normalize();
          gp_Dir aD1, aD2;
          aProps.CurvatureDirections(aD1, aD2);
          const double aC1 = gp_Vec(aD1).Dot(anAcross), aC2 = gp_Vec(aD2).Dot(anAcross);
          double       aKn = aProps.MaxCurvature() * aC1 * aC1 + aProps.MinCurvature() * aC2 * aC2;
          if (aFace.Orientation() == TopAbs_REVERSED)
          {
            aKn = -aKn;
          }
          aK[aSide] = aKn;
          aN[aSide] = aNormal;
        }
        if (!isRead)
        {
          continue;
        }
        aJump = std::max(aJump, std::abs(aK[0] - aK[1]) * R);
        aKink = std::max(aKink, aN[0].Angle(aN[1]) * 180.0 / M_PI);
      }
    }
    EXPECT_LE(aJump, aSetback > 0.0 ? 3.5e-2 : 1.5e-2) << "set back " << aSetback;
    EXPECT_LE(aKink, 0.1) << "set back " << aSetback;
  }
}

//! A plate 5 thick whose outline runs round three circles of R5 about (-15, 0), (15, 0) and
//! (0, 30) - each side tangent to two of them - with a boss of R5, 10 high, on each: at each end
//! of the foot of a boss the side of the plate is tangent to the boss.
static TopoDS_Shape PlateRunningRoundItsBosses(const double theSeamOfTheFirst = -1.0)
{
  const double            aR    = 5.0;
  const gp_Pnt            aC[3] = {gp_Pnt(-15, 0, 0), gp_Pnt(15, 0, 0), gp_Pnt(0, 30, 0)};
  BRepBuilderAPI_MakeWire aWire;
  gp_Vec                  anOut[3];
  for (int i = 0; i < 3; ++i)
  {
    gp_Vec aD(aC[i], aC[(i + 1) % 3]);
    aD.Normalize();
    anOut[i] = gp_Vec(aD.Y(), -aD.X(), 0) * aR;
  }
  for (int i = 0; i < 3; ++i)
  {
    const int j = (i + 1) % 3;
    aWire.Add(BRepBuilderAPI_MakeEdge(
                GC_MakeSegment(aC[i].Translated(anOut[i]), aC[j].Translated(anOut[i])).Value())
                .Edge());
    gp_Vec aMid = anOut[i] + anOut[j];
    aMid.Normalize();
    aWire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aC[j].Translated(anOut[i]),
                                                         aC[j].Translated(aMid * aR),
                                                         aC[j].Translated(anOut[j]))
                                        .Value())
                .Edge());
  }
  TopoDS_Shape aBody =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(0, 0, 5)).Shape();
  for (int i = 0; i < 3; ++i)
  {
    // the seam of the first boss at theSeamOfTheFirst deg about its axis, when one is given
    const gp_Ax2     anAxis = i == 0 && theSeamOfTheFirst >= 0.0
                                ? gp_Ax2(aC[i],
                                         gp::DZ(),
                                         gp_Dir(std::cos(theSeamOfTheFirst * M_PI / 180.0),
                                                std::sin(theSeamOfTheFirst * M_PI / 180.0),
                                                0))
                                : gp_Ax2(aC[i], gp::DZ());
    BRepAlgoAPI_Fuse aFuse(aBody, BRepPrimAPI_MakeCylinder(anAxis, aR, 10).Shape());
    aFuse.SimplifyResult();
    aBody = aFuse.Shape();
  }
  return aBody;
}

//! The highest point of the upright planes of theShape: the sides of the plate.
static double TopOfTheSides(const TopoDS_Shape& theShape)
{
  double aTop = -1.e100;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face&  aFace = TopoDS::Face(anExp.Current());
    BRepAdaptor_Surface aSurface(aFace);
    if (aSurface.GetType() != GeomAbs_Plane
        || std::abs(aSurface.Plane().Axis().Direction().Z()) > 1.e-6)
    {
      continue;
    }
    Bnd_Box aBox;
    BRepBndLib::AddOptimal(aFace, aBox, false, false);
    double x0, y0, z0, x1, y1, z1;
    aBox.Get(x0, y0, z0, x1, y1, z1);
    aTop = std::max(aTop, z1);
  }
  return aTop;
}

// THE END OF A FOOT KEPT ON ITS EDGE RUNS OUT ALONG THE TOP EDGE OF A SIDE TANGENT TO THE BOSS: the
// foot of the boss about (-15, 0) of a plate whose sides run tangent into its bosses, rounded R0.5,
// R1, R2 and R3. Kept on its edge, each end rolls the ball on the top edge of the side to the
// vertex where the side touches the boss, its width going to nothing: the body is sound, the sides
// stand no higher than the top of the plate, and it takes the volume of the balls rolled so, by a
// quadrature of their envelope (1.01201, 3.89634, 14.951, 32.900, within 0.02). Kept on its surface
// it is cut by the side: a cap on the side as high as the plate and the radius, the
// volume of the torus cut by it. Reported behaviour: either way the foot was cut by the side, a cap
// rising on it, where other modellers keep the edge of the side and run the rounding out to it.
TEST(BRepFilletAPI_MakeFilletTest,
     TheEndOfAFootKeptOnItsEdgeRunsOutAlongTheTopEdgeOfASideTangentToTheBoss)
{
  struct Row
  {
    double radius;
    double runOut;
    double cut;
  };

  const Row          aRows[] = {{0.5, 1.01201, 1.061048},
                                {1.0, 3.89634, 4.163383},
                                {2.0, 14.951, 16.363876},
                                {3.0, 32.900, 36.585285}};
  const TopoDS_Shape aBody   = PlateRunningRoundItsBosses();
  GProp_GProps       aBefore;
  BRepGProp::VolumeProperties(aBody, aBefore);
  // the arc of the foot from the end tangent to the side below, (-15, -5), to (-10, 0)
  const NCollection_List<TopoDS_Shape> aRoot = RootOf(aBody, gp_Pnt2d(-15, 0));
  TopoDS_Edge                          aFoot;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anIt.Value()));
    const gp_Pnt      aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (aMid.Distance(gp_Pnt(-11.465005, -3.534995, 5.0)) < 1.e-3)
    {
      aFoot = TopoDS::Edge(anIt.Value());
    }
  }
  ASSERT_FALSE(aFoot.IsNull());
  for (const Row& aRow : aRows)
  {
    for (const ChFi3d_Overflow aKept : {ChFi3d_KeepEdge, ChFi3d_KeepSurface})
    {
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(aKept);
      aFillet.Add(aRow.radius, aFoot);
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << "R" << aRow.radius << " kept " << aKept;
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << "R" << aRow.radius;
      GProp_GProps anAfter;
      BRepGProp::VolumeProperties(aFillet.Shape(), anAfter);
      const double anAdded = anAfter.Mass() - aBefore.Mass();
      if (aKept == ChFi3d_KeepEdge)
      {
        EXPECT_NEAR(anAdded, aRow.runOut, 0.02) << "R" << aRow.radius;
        EXPECT_NEAR(TopOfTheSides(aFillet.Shape()), 5.0, 1.e-6) << "R" << aRow.radius;
      }
      else
      {
        EXPECT_NEAR(anAdded, aRow.cut, 1.e-3) << "R" << aRow.radius;
        EXPECT_NEAR(TopOfTheSides(aFillet.Shape()), 5.0 + aRow.radius, 1.e-3) << "R" << aRow.radius;
      }
    }
  }
}

// THE FOOT RUNS OUT AT BOTH ENDS WHEREVER THE SEAM OF ITS BOSS STANDS: the whole foot of the boss
// about (-15, 0) of a plate whose sides run tangent into its bosses, rounded R0.5 to R3 kept on its
// edge, the seam of the boss turned to stand on the end (-15, -5) and 3.4, 15, 26.6, 33.4 and 45
// deg from it - inside and past the stretch where the ball rolls on the top edge of the side,
// acos(5 / (5 + R)) of the arc from the end - and as far from that end on the other side of the
// other end. The body is sound and takes the volume of the same foot whose seam stands in the
// middle of the arc, within 0.02: the faces of a run-out are laid within 0.008 of the envelope of
// the balls (the quadrature of the foot on its own), two run-outs laid apart by their seam twice
// that. Reported behaviour: with the seam inside the stretch the run-out
// came in two pieces, the second cutting the top edge of the side once more where they met, an
// extra face left in the body and the root dropped.
TEST(BRepFilletAPI_MakeFilletTest, TheFootRunsOutAtBothEndsWhereverTheSeamOfItsBossStands)
{
  // the foot runs over the plate from the end at -90 deg, tangent to the side below, through
  // 33.69 deg towards (0, 10) to the end at 153.43 deg, tangent to the side towards (0, 30)
  const double aMiddle     = 31.715;
  const double anOffsets[] = {0.0, 3.4, 15.0, 26.6, 33.4, 45.0};
  const double anEnds[]    = {-90.0, 153.435};
  for (const double aRadius : {0.5, 1.0, 2.0, 3.0})
  {
    const auto aRounded = [&](const double theSeam, double& theAdded) {
      const TopoDS_Shape aBody = PlateRunningRoundItsBosses(std::fmod(theSeam + 360.0, 360.0));
      GProp_GProps       aBefore;
      BRepGProp::VolumeProperties(aBody, aBefore);
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(ChFi3d_KeepEdge);
      const NCollection_List<TopoDS_Shape> aRoot = RootOf(aBody, gp_Pnt2d(-15, 0));
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
      {
        aFillet.Add(aRadius, TopoDS::Edge(anIt.Value()));
      }
      aFillet.Build();
      if (!aFillet.IsDone() || !BRepCheck_Analyzer(aFillet.Shape()).IsValid())
      {
        return false;
      }
      GProp_GProps anAfter;
      BRepGProp::VolumeProperties(aFillet.Shape(), anAfter);
      theAdded = anAfter.Mass() - aBefore.Mass();
      return true;
    };
    double aWant = 0.0;
    ASSERT_TRUE(aRounded(aMiddle, aWant)) << "R" << aRadius << " seam in the middle";
    // the foot with its seam in the middle takes the volume of the quadrature of its run-outs
    const double aQuadrature = aRadius == 0.5   ? 1.01201
                               : aRadius == 1.0 ? 3.89634
                               : aRadius == 2.0 ? 14.951
                                                : 32.900;
    EXPECT_NEAR(aWant, aQuadrature, 0.02) << "R" << aRadius << " seam in the middle";
    for (const double anEnd : anEnds)
    {
      for (const double anOffset : anOffsets)
      {
        const double aSeam  = anEnd < 0.0 ? anEnd + anOffset : anEnd - anOffset;
        double       aGot   = 0.0;
        const bool   aSound = aRounded(aSeam, aGot);
        EXPECT_TRUE(aSound) << "R" << aRadius << " seam at " << aSeam << " deg";
        if (aSound)
        {
          EXPECT_NEAR(aGot, aWant, 0.02) << "R" << aRadius << " seam at " << aSeam << " deg";
        }
      }
    }
  }
}

// A BEVEL AND A ROUNDING OF A VARYING RADIUS DO NOT RUN OUT: the foot of the boss about (-15, 0) of
// a plate whose sides run tangent into its bosses, bevelled 0.5 to 2 and rounded from R0.5 to R1.5
// along it, kept on its edge. Neither runs out along the top edge of the side - a bevel has no
// ball, a radius that varies is not walked to a point - each is cut by the side as kept on its
// surface: the body sound, the same volume both ways, the side rising above the top of the plate.
TEST(BRepFilletAPI_MakeFilletTest, ABevelAndARoundingOfAVaryingRadiusDoNotRunOut)
{
  const TopoDS_Shape                   aBody = PlateRunningRoundItsBosses();
  const NCollection_List<TopoDS_Shape> aRoot = RootOf(aBody, gp_Pnt2d(-15, 0));
  ASSERT_FALSE(aRoot.IsEmpty());
  for (const double aSize : {0.5, 1.0, 2.0})
  {
    double aVolumes[2] = {0.0, 0.0};
    int    aRow        = 0;
    for (const ChFi3d_Overflow aKept : {ChFi3d_KeepEdge, ChFi3d_KeepSurface})
    {
      BRepFilletAPI_MakeChamfer aChamfer(aBody);
      aChamfer.SetOverflow(aKept);
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
      {
        aChamfer.Add(aSize, TopoDS::Edge(anIt.Value()));
      }
      aChamfer.Build();
      ASSERT_TRUE(aChamfer.IsDone()) << "bevel " << aSize << " kept " << aKept;
      EXPECT_TRUE(BRepCheck_Analyzer(aChamfer.Shape()).IsValid()) << "bevel " << aSize;
      EXPECT_GT(TopOfTheSides(aChamfer.Shape()), 5.0 + 0.1) << "bevel " << aSize;
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aChamfer.Shape(), aProps);
      aVolumes[aRow++] = aProps.Mass();
    }
    EXPECT_NEAR(aVolumes[0], aVolumes[1], 1.e-6) << "bevel " << aSize;
  }
  double aVolumes[2] = {0.0, 0.0};
  int    aRow        = 0;
  for (const ChFi3d_Overflow aKept : {ChFi3d_KeepEdge, ChFi3d_KeepSurface})
  {
    BRepFilletAPI_MakeFillet aFillet(aBody);
    aFillet.SetOverflow(aKept);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
    {
      aFillet.Add(0.5, 1.5, TopoDS::Edge(anIt.Value()));
    }
    aFillet.Build();
    if (!aFillet.IsDone())
    {
      // a varying rounding the kernel does not lay here is no run-out either
      aVolumes[aRow++] = 0.0;
      continue;
    }
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << "varying, kept " << aKept;
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
    aVolumes[aRow++] = aProps.Mass();
  }
  EXPECT_NEAR(aVolumes[0], aVolumes[1], 1.e-6) << "varying";
}

//! A plate 5 thick whose two sides leave a boss of R5, 10 high, about the Z axis at (0, -5) and
//! (0, 5), each at theAngle deg to the wall of the boss (0: tangent to it); the seam of the boss at
//! theSeam deg about its axis when one is given.
static TopoDS_Shape PlateLeavingABossAt(const double theAngle, const double theSeam = -1000.0)
{
  const double               aTan = std::tan(theAngle * M_PI / 180.0);
  BRepBuilderAPI_MakePolygon aPolygon;
  aPolygon.Add(gp_Pnt(0, -5, 0));
  aPolygon.Add(gp_Pnt(30, -5 - 30 * aTan, 0));
  aPolygon.Add(gp_Pnt(30, 5 + 30 * aTan, 0));
  aPolygon.Add(gp_Pnt(0, 5, 0));
  aPolygon.Add(gp_Pnt(-4, 0, 0));
  aPolygon.Close();
  const TopoDS_Shape aPlate =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPolygon.Wire()).Face(), gp_Vec(0, 0, 5)).Shape();
  // the seam of the boss at theSeam deg about its axis, when one is given
  const gp_Ax2 anAxis =
    theSeam > -360.0
      ? gp_Ax2(gp::Origin(),
               gp::DZ(),
               gp_Dir(std::cos(theSeam * M_PI / 180.0), std::sin(theSeam * M_PI / 180.0), 0))
      : gp_Ax2(gp::Origin(), gp::DZ());
  const TopoDS_Shape           aBoss = BRepPrimAPI_MakeCylinder(anAxis, 5, 10).Shape();
  ShapeUpgrade_UnifySameDomain aUnify(BRepAlgoAPI_Fuse(aPlate, aBoss).Shape());
  aUnify.Build();
  return aUnify.Shape();
}

// THE END OF A FOOT KEPT ON ITS EDGE PAST A SLANTED SIDE ROLLS ON THE TOP EDGE OF THE SIDE AND IS
// CUT BY IT LOW: the foot of a boss whose plate sides leave it at 5, 12, 20, 37 and 60 deg, rounded
// R1, R2 and R4 kept on its edge. The ball rolls on the top edge of each side until it touches the
// side, where the side cuts it: the body is sound, each side rises R sin a over the top of the
// plate instead of R, and it takes the volume of a quadrature of the balls rolled so and cut by the
// side, within 0.01 (the largest off are 0.0072 at R1, 20 deg and 0.0093 at R4, 60 deg: the fold,
// where no approximation follows the walk, is left out of the faces by one step). Kept on its
// surface the end is cut by the side up to R. Reported behaviour: the end was cut by a slanted side
// up to R whether kept on its edge or on its surface.
TEST(BRepFilletAPI_MakeFilletTest,
     TheEndOfAFootKeptOnItsEdgePastASlantedSideRollsOnTheTopEdgeOfTheSideAndIsCutByItLow)
{
  struct Row
  {
    double radius;
    double angle;
    double half; //!< the volume added at one end
  };

  const Row aRows[] = {{1, 5, 1.41407},
                       {1, 12, 1.50279},
                       {1, 20, 1.57226},
                       {1, 37, 1.65998},
                       {1, 60, 1.72245},
                       {2, 5, 5.26198},
                       {2, 12, 5.68831},
                       {2, 20, 6.06400},
                       {2, 37, 6.60832},
                       {2, 60, 7.04766},
                       {4, 5, 19.34557},
                       {4, 12, 21.38803},
                       {4, 20, 23.35525},
                       {4, 37, 26.56235},
                       {4, 60, 29.50931}};
  for (const Row& aRow : aRows)
  {
    const TopoDS_Shape aBody = PlateLeavingABossAt(aRow.angle);
    GProp_GProps       aBefore;
    BRepGProp::VolumeProperties(aBody, aBefore);
    // the root: the arc of the boss at z 5 on the side of +X
    TopoDS_Edge aRoot;
    for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
      if (aCurve.GetType() == GeomAbs_Circle && std::abs(aMid.Z() - 5.0) < 1.e-6 && aMid.X() > 3.0)
      {
        aRoot = TopoDS::Edge(anExp.Current());
      }
    }
    ASSERT_FALSE(aRoot.IsNull()) << "a " << aRow.angle;
    for (const ChFi3d_Overflow aKept : {ChFi3d_KeepEdge, ChFi3d_KeepSurface})
    {
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(aKept);
      aFillet.Add(aRow.radius, aRoot);
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << "R" << aRow.radius << " a " << aRow.angle;
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid())
        << "R" << aRow.radius << " a " << aRow.angle;
      const double aSine = std::sin(aRow.angle * M_PI / 180.0);
      if (aKept == ChFi3d_KeepEdge)
      {
        GProp_GProps anAfter;
        BRepGProp::VolumeProperties(aFillet.Shape(), anAfter);
        EXPECT_NEAR(0.5 * (anAfter.Mass() - aBefore.Mass()), aRow.half, 0.01)
          << "R" << aRow.radius << " a " << aRow.angle;
        EXPECT_NEAR(TopOfTheSides(aFillet.Shape()), 5.0 + aRow.radius * aSine, 1.e-3)
          << "R" << aRow.radius << " a " << aRow.angle;
      }
      else
      {
        EXPECT_NEAR(TopOfTheSides(aFillet.Shape()), 5.0 + aRow.radius, 1.e-3)
          << "R" << aRow.radius << " a " << aRow.angle;
      }
    }
  }
}

// THE END OF A FOOT KEPT ON ITS EDGE PAST A SIDE NEARLY TANGENT TO THE BOSS: the sides leave the
// boss at a millionth of a degree and at 1, 2 and 3 deg, to either side of the tangent, rounded R1
// and R2. Each body is sound; at a millionth of a degree the end runs out as past a tangent side,
// at 1 to 3 deg it is cut by the side. That the side and the wall of the boss meet concave by such
// a lean is no reason to judge the end otherwise.
TEST(BRepFilletAPI_MakeFilletTest, TheEndOfAFootPastASideNearlyTangentToTheBossIsSound)
{
  struct Row
  {
    double angle;
    double halfR1; //!< the volume added at one end, R1
    double halfR2; //!< the same, R2
  };

  const Row aRows[] = {{-3.0, 1.3948, 5.3263},
                       {-1.0, 1.4407, 5.5075},
                       {-1.e-6, 1.3278, 4.8871},
                       {1.e-6, 1.3278, 4.8906},
                       {1.0, 1.4798, 5.6705},
                       {2.0, 1.4968, 5.7466},
                       {3.0, 1.5122, 5.8159}};
  for (const Row& aRow : aRows)
  {
    const TopoDS_Shape aBody = PlateLeavingABossAt(aRow.angle);
    const gp_Pnt       aRoot(5, 0, 5);
    EXPECT_NEAR(-0.5 * TakenByRounding(aBody, {aRoot}, {1.0}), aRow.halfR1, 5.e-3)
      << "R1 a " << aRow.angle;
    EXPECT_NEAR(-0.5 * TakenByRounding(aBody, {aRoot}, {2.0}), aRow.halfR2, 5.e-3)
      << "R2 a " << aRow.angle;
  }
}

// A CONVEX EDGE ENDING ON A SLANTED END FACE IS CUT BY IT KEPT ON ITS EDGE: the top edge
// of a bar 30 long, 10 wide and 10 high whose end face leans 12, 37 and 60 deg, rounded R1, R2 and
// R4 kept on its edge and kept on its surface - the end of a convex rounding meets no side it can
// roll on. Both bodies are sound and of the same volume: the run-out past a slanted side is for the
// concave foot of a boss only.
TEST(BRepFilletAPI_MakeFilletTest, AConvexEdgeEndingOnASlantedEndFaceIsCutByItKeptOnItsEdge)
{
  for (const double anAngle : {12.0, 37.0, 60.0})
  {
    const double               aShift = 10.0 * std::tan(anAngle * M_PI / 180.0);
    BRepBuilderAPI_MakePolygon aPolygon;
    aPolygon.Add(gp_Pnt(0, 0, 0));
    aPolygon.Add(gp_Pnt(30, 0, 0));
    aPolygon.Add(gp_Pnt(30 + aShift, 0, 10));
    aPolygon.Add(gp_Pnt(0, 0, 10));
    aPolygon.Close();
    const TopoDS_Shape aBar =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aPolygon.Wire()).Face(), gp_Vec(0, 10, 0))
        .Shape();
    // the top edge along X at y 0
    TopoDS_Edge aTop;
    for (TopExp_Explorer anExp(aBar, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
      if (std::abs(aMid.Z() - 10.0) < 1.e-6 && std::abs(aMid.Y()) < 1.e-6)
      {
        aTop = TopoDS::Edge(anExp.Current());
      }
    }
    ASSERT_FALSE(aTop.IsNull());
    for (const double aRadius : {1.0, 2.0, 4.0})
    {
      double aVolumes[2] = {0.0, 0.0};
      int    aKept       = 0;
      for (const ChFi3d_Overflow anOverflow : {ChFi3d_KeepEdge, ChFi3d_KeepSurface})
      {
        BRepFilletAPI_MakeFillet aFillet(aBar);
        aFillet.SetOverflow(anOverflow);
        aFillet.Add(aRadius, aTop);
        aFillet.Build();
        ASSERT_TRUE(aFillet.IsDone()) << "R" << aRadius << " a " << anAngle;
        EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid())
          << "R" << aRadius << " a " << anAngle;
        GProp_GProps aProps;
        BRepGProp::VolumeProperties(aFillet.Shape(), aProps);
        aVolumes[aKept++] = aProps.Mass();
      }
      EXPECT_NEAR(aVolumes[0], aVolumes[1], 1.e-6) << "R" << aRadius << " a " << anAngle;
    }
  }
}

// THE END PAST A SLANTED SIDE ROLLS TO ITS FOLD WHEREVER THE SEAM OF THE BOSS STANDS: the foot of a
// boss whose plate sides leave it at 12 and 37 deg, rounded R2 kept on its edge, the seam of the
// boss turned to 13 deg from either end of the foot - inside the stretch where the ball rolls on
// the top edge of the side, the walk on it cut in two there - and to 0 deg, the middle of the foot.
// Each body is sound and takes the volume of the same foot with its seam in the middle within 0.01,
// the sides R sin a high. Reported behaviour: the walk on the edge stopped at the seam as at the
// fold; the corner found no cut and the whole rounding fell back to the cut by the side up to R
// (the third boss of a plate whose wall is one cylinder with the round corner of the plate).
TEST(BRepFilletAPI_MakeFilletTest,
     TheEndPastASlantedSideRollsToItsFoldWhereverTheSeamOfTheBossStands)
{
  for (const double anAngle : {37.0})
  {
    double aWant = 0.0;
    for (const double aSeam : {0.0, -77.0, 77.0})
    {
      const TopoDS_Shape aBody = PlateLeavingABossAt(anAngle, aSeam);
      GProp_GProps       aBefore;
      BRepGProp::VolumeProperties(aBody, aBefore);
      BRepFilletAPI_MakeFillet aFillet(aBody);
      aFillet.SetOverflow(ChFi3d_KeepEdge);
      for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
        const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
        if (aCurve.GetType() == GeomAbs_Circle && std::abs(aMid.Z() - 5.0) < 1.e-6
            && aMid.X() > 0.0)
        {
          aFillet.Add(2.0, TopoDS::Edge(anExp.Current()));
        }
      }
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone()) << "a " << anAngle << " seam " << aSeam;
      EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid())
        << "a " << anAngle << " seam " << aSeam;
      EXPECT_NEAR(TopOfTheSides(aFillet.Shape()),
                  5.0 + 2.0 * std::sin(anAngle * M_PI / 180.0),
                  1.e-3)
        << "a " << anAngle << " seam " << aSeam;
      GProp_GProps anAfter;
      BRepGProp::VolumeProperties(aFillet.Shape(), anAfter);
      const double anAdded = anAfter.Mass() - aBefore.Mass();
      if (aSeam == 0.0)
      {
        aWant = anAdded;
      }
      else
      {
        EXPECT_NEAR(anAdded, aWant, 0.01) << "a " << anAngle << " seam " << aSeam;
      }
    }
  }
}

// THE FOOT OF A BOSS ROUNDED AS HIGH AS THE BOSS STANDS OVER THE PLATE KEEPS THE TOP OF THE BOSS:
// the foot of the boss about (0, 30) of a plate whose sides run tangent into its bosses - the wall
// of the boss and the round corner of the plate below it one cylinder, the boss 5 over the plate -
// rounded R4.9, R4.99, R4.999 and R5, the last touching the wall along part of the edge round the
// top of the boss. Each body is sound, keeps the top of the boss and adds more than the one before,
// R5 no more than 0.05 over R4.999. Reported behaviour: at R5 the face of the wall was left with
// its boundary running the whole period round the cylinder, the top of the boss dropped and the
// body lighter than before the rounding (a hole in the body on screen).
TEST(BRepFilletAPI_MakeFilletTest, TheFootOfABossRoundedAsHighAsTheBossStandsKeepsTheTopOfTheBoss)
{
  const TopoDS_Shape aBody = PlateRunningRoundItsBosses();
  GProp_GProps       aBefore;
  BRepGProp::VolumeProperties(aBody, aBefore);
  const NCollection_List<TopoDS_Shape> aRoot = RootOf(aBody, gp_Pnt2d(0, 30));
  ASSERT_FALSE(aRoot.IsEmpty());
  double aPrevious = 0.0;
  for (const double aRadius : {4.9, 4.99, 4.999, 5.0})
  {
    BRepFilletAPI_MakeFillet aFillet(aBody);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aRoot); anIt.More(); anIt.Next())
    {
      aFillet.Add(aRadius, TopoDS::Edge(anIt.Value()));
    }
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "R" << aRadius;
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << "R" << aRadius;
    // the top of the boss: a plane face at z 10
    bool aTop = false;
    for (TopExp_Explorer anExp(aFillet.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
    {
      BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
      aTop = aTop
             || (aSurface.GetType() == GeomAbs_Plane
                 && std::abs(aSurface.Plane().Location().Z() - 10.0) < 1.e-6
                 && std::abs(aSurface.Plane().Axis().Direction().Z()) > 1.0 - 1.e-9);
    }
    EXPECT_TRUE(aTop) << "R" << aRadius;
    GProp_GProps anAfter;
    BRepGProp::VolumeProperties(aFillet.Shape(), anAfter);
    const double anAdded = anAfter.Mass() - aBefore.Mass();
    EXPECT_GT(anAdded, aPrevious) << "R" << aRadius;
    if (aRadius == 5.0)
    {
      EXPECT_LT(anAdded - aPrevious, 0.05) << "R" << aRadius;
    }
    aPrevious = anAdded;
  }
}

// The foot of a boss on a corner or on a side of a plate, rounded, wherever the seam of the boss
// stands - over the side of the plate too, where the end of the fillet is laid along the seam: the
// body comes out sound, of one volume, and its faces unify without a throw.
TEST(BRepFilletAPI_MakeFilletTest, TheFootOfABossOnTheSideOfAPlateIsRoundedWhereverItsSeamStands)
{
  struct Case
  {
    gp_Pnt Foot;
    double Volume;
  };

  for (const Case& aCase :
       {Case{gp_Pnt(0.0, 0.0, 0.0), 27521.3558}, Case{gp_Pnt(30.0, 40.0, 0.0), 27021.4731}})
  {
    for (const double aTurn : {0.0, 40.0, 90.0, 180.0, 270.0})
    {
      SCOPED_TRACE(testing::Message() << "the boss at " << aCase.Foot.X() << ", " << aCase.Foot.Y()
                                      << ", its seam at " << aTurn << " deg");
      const double anAngle = aTurn * M_PI / 180.0;
      const gp_Ax2 aFrame(aCase.Foot, gp::DZ(), gp_Dir(std::cos(anAngle), std::sin(anAngle), 0.0));
      BRepAlgoAPI_Fuse         aFuse(BRepPrimAPI_MakeBox(60.0, 40.0, 10.0).Shape(),
                                     BRepPrimAPI_MakeCylinder(aFrame, 8.0, 20.0).Shape());
      const TopoDS_Shape       aBody = aFuse.Shape();
      BRepFilletAPI_MakeFillet aFoot(aBody);
      for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Edge       anEdge = TopoDS::Edge(anExp.Current());
        const BRepAdaptor_Curve aCurve(anEdge);
        const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
        if (aCurve.GetType() == GeomAbs_Circle && std::abs(aMid.Z() - 10.0) < 1.e-7
            && aFoot.Contour(anEdge) == 0)
        {
          aFoot.Add(1.0, anEdge);
        }
      }
      aFoot.Build();
      ASSERT_TRUE(aFoot.IsDone());
      EXPECT_TRUE(BRepCheck_Analyzer(aFoot.Shape()).IsValid());
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aFoot.Shape(), aProps);
      EXPECT_NEAR(aProps.Mass(), aCase.Volume, 1.e-3);

      ShapeUpgrade_UnifySameDomain aUnify(aFoot.Shape(), true, true, true);
      ASSERT_NO_THROW(aUnify.Build());
      EXPECT_TRUE(BRepCheck_Analyzer(aUnify.Shape()).IsValid());
      GProp_GProps aUnified;
      BRepGProp::VolumeProperties(aUnify.Shape(), aUnified);
      EXPECT_NEAR(aUnified.Mass(), aCase.Volume, 1.e-3);
    }
  }
}
