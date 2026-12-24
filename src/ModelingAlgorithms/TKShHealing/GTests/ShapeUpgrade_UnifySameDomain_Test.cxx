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

#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom2d_Line.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_List.hxx>
#include <NCollection_IndexedMap.hxx>
#include <Precision.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Wire.hxx>
#include <TopTools_ShapeMapHasher.hxx>

#include <cmath>
#include <string>

//=================================================================================================
// ShapeUpgrade_UnifySameDomain Tests
//=================================================================================================

namespace
{
struct MissingPCurveShape
{
  TopoDS_Shell Shell;
  TopoDS_Face  ReferenceFace;
  TopoDS_Edge  MissingPCurveEdge;
  TopoDS_Edge  ValidPCurveEdge;
};

static TopoDS_Vertex makeVertex(BRep_Builder& theBuilder, const gp_Pnt& thePoint)
{
  TopoDS_Vertex aVertex;
  theBuilder.MakeVertex(aVertex, thePoint, Precision::Confusion());
  return aVertex;
}

static TopoDS_Edge makeEdge(BRep_Builder&                    theBuilder,
                            const occ::handle<Geom_Surface>& theSurface,
                            const TopLoc_Location&           theLocation,
                            const TopoDS_Vertex&             theFirst,
                            const TopoDS_Vertex&             theLast,
                            const bool                       theAddPCurve)
{
  BRepBuilderAPI_MakeEdge anEdgeMaker(theFirst, theLast);
  if (!anEdgeMaker.IsDone())
  {
    return TopoDS_Edge();
  }

  TopoDS_Edge anEdge = anEdgeMaker.Edge();
  if (theAddPCurve)
  {
    const gp_Pnt&  aFirstPoint = BRep_Tool::Pnt(theFirst);
    const gp_Pnt&  aLastPoint  = BRep_Tool::Pnt(theLast);
    const gp_Pnt2d aFirstPoint2d(std::atan2(aFirstPoint.Y(), aFirstPoint.X()), aFirstPoint.Z());
    const gp_Pnt2d aLastPoint2d(std::atan2(aLastPoint.Y(), aLastPoint.X()), aLastPoint.Z());
    const gp_Vec2d aDirection(aFirstPoint2d, aLastPoint2d);
    occ::handle<Geom2d_Curve> aPCurve = new Geom2d_Line(aFirstPoint2d, gp_Dir2d(aDirection));
    theBuilder.UpdateEdge(anEdge, aPCurve, theSurface, theLocation, Precision::Confusion());
    theBuilder.Range(anEdge, 0.0, aDirection.Magnitude());
  }
  return anEdge;
}

static MissingPCurveShape makeMissingPCurveShape(BRep_Builder& theBuilder)
{
  const occ::handle<Geom_CylindricalSurface> aSurface = new Geom_CylindricalSurface(gp::XOY(), 1.0);
  const TopLoc_Location                      aLocation;
  const TopoDS_Vertex aVertexA = makeVertex(theBuilder, aSurface->Value(0.0, 0.0));
  const TopoDS_Vertex aVertexB = makeVertex(theBuilder, aSurface->Value(1.0, 0.0));
  const TopoDS_Vertex aVertexC = makeVertex(theBuilder, aSurface->Value(1.0, 1.0));
  const TopoDS_Vertex aVertexD = makeVertex(theBuilder, aSurface->Value(0.5, -1.0));
  const TopoDS_Vertex aVertexE = makeVertex(theBuilder, aSurface->Value(0.5, 1.0));

  const TopoDS_Edge aCommonEdge =
    makeEdge(theBuilder, aSurface, aLocation, aVertexA, aVertexB, true);
  const TopoDS_Edge anEdgeBC = makeEdge(theBuilder, aSurface, aLocation, aVertexB, aVertexC, false);
  const TopoDS_Edge anEdgeCB = makeEdge(theBuilder, aSurface, aLocation, aVertexC, aVertexB, true);
  const TopoDS_Edge anEdgeBD = makeEdge(theBuilder, aSurface, aLocation, aVertexB, aVertexD, true);
  const TopoDS_Edge anEdgeDA = makeEdge(theBuilder, aSurface, aLocation, aVertexD, aVertexA, true);
  const TopoDS_Edge anEdgeAE = makeEdge(theBuilder, aSurface, aLocation, aVertexA, aVertexE, true);
  const TopoDS_Edge anEdgeEB = makeEdge(theBuilder, aSurface, aLocation, aVertexE, aVertexB, true);

  TopoDS_Wire aSelfTouchingWire;
  theBuilder.MakeWire(aSelfTouchingWire);
  theBuilder.Add(aSelfTouchingWire, aCommonEdge);
  theBuilder.Add(aSelfTouchingWire, anEdgeBC);
  theBuilder.Add(aSelfTouchingWire, anEdgeCB);
  theBuilder.Add(aSelfTouchingWire, anEdgeBD);
  theBuilder.Add(aSelfTouchingWire, anEdgeDA);
  aSelfTouchingWire.Closed(true);

  TopoDS_Face aSelfTouchingFace;
  theBuilder.MakeFace(aSelfTouchingFace, aSurface, aLocation, Precision::Confusion());
  theBuilder.Add(aSelfTouchingFace, aSelfTouchingWire);

  TopoDS_Edge aReversedCommonEdge = aCommonEdge;
  aReversedCommonEdge.Reverse();
  TopoDS_Wire aSecondWire;
  theBuilder.MakeWire(aSecondWire);
  theBuilder.Add(aSecondWire, aReversedCommonEdge);
  theBuilder.Add(aSecondWire, anEdgeAE);
  theBuilder.Add(aSecondWire, anEdgeEB);
  aSecondWire.Closed(true);

  TopoDS_Face aSecondFace;
  theBuilder.MakeFace(aSecondFace, aSurface, aLocation, Precision::Confusion());
  theBuilder.Add(aSecondFace, aSecondWire);

  MissingPCurveShape aResult;
  theBuilder.MakeShell(aResult.Shell);
  theBuilder.Add(aResult.Shell, aSelfTouchingFace);
  theBuilder.Add(aResult.Shell, aSecondFace);
  aResult.ReferenceFace     = aSelfTouchingFace;
  aResult.MissingPCurveEdge = anEdgeBC;
  aResult.ValidPCurveEdge   = anEdgeBD;
  return aResult;
}

static MissingPCurveShape makeMissingPCurveTransformationShape(BRep_Builder& theBuilder)
{
  const occ::handle<Geom_CylindricalSurface> aSurface = new Geom_CylindricalSurface(gp::XOY(), 1.0);
  const TopLoc_Location                      aLocation;
  const TopoDS_Vertex aVertexA = makeVertex(theBuilder, aSurface->Value(0.0, 0.0));
  const TopoDS_Vertex aVertexB = makeVertex(theBuilder, aSurface->Value(0.5, 0.0));
  const TopoDS_Vertex aVertexC = makeVertex(theBuilder, aSurface->Value(0.5, 1.0));
  const TopoDS_Vertex aVertexD = makeVertex(theBuilder, aSurface->Value(0.0, 1.0));
  const TopoDS_Vertex aVertexE = makeVertex(theBuilder, aSurface->Value(1.0, 0.0));
  const TopoDS_Vertex aVertexF = makeVertex(theBuilder, aSurface->Value(1.0, 1.0));

  const TopoDS_Edge anEdgeAB = makeEdge(theBuilder, aSurface, aLocation, aVertexA, aVertexB, true);
  const TopoDS_Edge anEdgeBC = makeEdge(theBuilder, aSurface, aLocation, aVertexB, aVertexC, true);
  const TopoDS_Edge anEdgeCD = makeEdge(theBuilder, aSurface, aLocation, aVertexC, aVertexD, true);
  const TopoDS_Edge anEdgeDA = makeEdge(theBuilder, aSurface, aLocation, aVertexD, aVertexA, true);
  const TopoDS_Edge anEdgeBE = makeEdge(theBuilder, aSurface, aLocation, aVertexB, aVertexE, false);
  const TopoDS_Edge anEdgeEF = makeEdge(theBuilder, aSurface, aLocation, aVertexE, aVertexF, true);
  const TopoDS_Edge anEdgeFC = makeEdge(theBuilder, aSurface, aLocation, aVertexF, aVertexC, true);

  TopoDS_Wire aLeftWire;
  theBuilder.MakeWire(aLeftWire);
  theBuilder.Add(aLeftWire, anEdgeAB);
  theBuilder.Add(aLeftWire, anEdgeBC);
  theBuilder.Add(aLeftWire, anEdgeCD);
  theBuilder.Add(aLeftWire, anEdgeDA);
  aLeftWire.Closed(true);

  TopoDS_Edge aReversedEdgeBC = anEdgeBC;
  aReversedEdgeBC.Reverse();
  TopoDS_Wire aRightWire;
  theBuilder.MakeWire(aRightWire);
  theBuilder.Add(aRightWire, anEdgeBE);
  theBuilder.Add(aRightWire, anEdgeEF);
  theBuilder.Add(aRightWire, anEdgeFC);
  theBuilder.Add(aRightWire, aReversedEdgeBC);
  aRightWire.Closed(true);

  MissingPCurveShape aResult;
  theBuilder.MakeFace(aResult.ReferenceFace, aSurface, aLocation, Precision::Confusion());
  theBuilder.Add(aResult.ReferenceFace, aLeftWire);
  TopoDS_Face aRightFace;
  theBuilder.MakeFace(aRightFace, aSurface, aLocation, Precision::Confusion());
  theBuilder.Add(aRightFace, aRightWire);
  theBuilder.MakeShell(aResult.Shell);
  theBuilder.Add(aResult.Shell, aResult.ReferenceFace);
  theBuilder.Add(aResult.Shell, aRightFace);
  aResult.MissingPCurveEdge = anEdgeBE;
  aResult.ValidPCurveEdge   = anEdgeBC;
  return aResult;
}

static bool addPlanarFacePair(BRep_Builder& theBuilder, TopoDS_Shell& theShell)
{
  const occ::handle<Geom_Surface> aNullSurface;
  const TopLoc_Location           aLocation;
  const TopoDS_Vertex             aVertex1 = makeVertex(theBuilder, gp_Pnt(3.0, 0.0, 0.0));
  const TopoDS_Vertex             aVertex2 = makeVertex(theBuilder, gp_Pnt(4.0, 0.0, 0.0));
  const TopoDS_Vertex             aVertex3 = makeVertex(theBuilder, gp_Pnt(4.0, 1.0, 0.0));
  const TopoDS_Vertex             aVertex4 = makeVertex(theBuilder, gp_Pnt(3.0, 1.0, 0.0));
  const TopoDS_Vertex             aVertex5 = makeVertex(theBuilder, gp_Pnt(5.0, 0.0, 0.0));
  const TopoDS_Vertex             aVertex6 = makeVertex(theBuilder, gp_Pnt(5.0, 1.0, 0.0));

  const TopoDS_Edge anEdge12 =
    makeEdge(theBuilder, aNullSurface, aLocation, aVertex1, aVertex2, false);
  const TopoDS_Edge anEdge23 =
    makeEdge(theBuilder, aNullSurface, aLocation, aVertex2, aVertex3, false);
  const TopoDS_Edge anEdge34 =
    makeEdge(theBuilder, aNullSurface, aLocation, aVertex3, aVertex4, false);
  const TopoDS_Edge anEdge41 =
    makeEdge(theBuilder, aNullSurface, aLocation, aVertex4, aVertex1, false);
  const TopoDS_Edge anEdge25 =
    makeEdge(theBuilder, aNullSurface, aLocation, aVertex2, aVertex5, false);
  const TopoDS_Edge anEdge56 =
    makeEdge(theBuilder, aNullSurface, aLocation, aVertex5, aVertex6, false);
  const TopoDS_Edge anEdge63 =
    makeEdge(theBuilder, aNullSurface, aLocation, aVertex6, aVertex3, false);
  if (anEdge12.IsNull() || anEdge23.IsNull() || anEdge34.IsNull() || anEdge41.IsNull()
      || anEdge25.IsNull() || anEdge56.IsNull() || anEdge63.IsNull())
  {
    return false;
  }

  BRepBuilderAPI_MakeWire aLeftWireMaker;
  aLeftWireMaker.Add(anEdge12);
  aLeftWireMaker.Add(anEdge23);
  aLeftWireMaker.Add(anEdge34);
  aLeftWireMaker.Add(anEdge41);
  if (!aLeftWireMaker.IsDone())
  {
    return false;
  }

  TopoDS_Edge aReversedEdge23 = anEdge23;
  aReversedEdge23.Reverse();
  BRepBuilderAPI_MakeWire aRightWireMaker;
  aRightWireMaker.Add(aReversedEdge23);
  aRightWireMaker.Add(anEdge25);
  aRightWireMaker.Add(anEdge56);
  aRightWireMaker.Add(anEdge63);
  if (!aRightWireMaker.IsDone())
  {
    return false;
  }

  const gp_Pln            aPlanarSurface(gp::XOY());
  BRepBuilderAPI_MakeFace aLeftFaceMaker(aPlanarSurface, aLeftWireMaker.Wire());
  BRepBuilderAPI_MakeFace aRightFaceMaker(aPlanarSurface, aRightWireMaker.Wire());
  if (!aLeftFaceMaker.IsDone() || !aRightFaceMaker.IsDone())
  {
    return false;
  }
  theBuilder.Add(theShell, aLeftFaceMaker.Face());
  theBuilder.Add(theShell, aRightFaceMaker.Face());
  return true;
}

static int countFaces(const TopoDS_Shape& theShape)
{
  int aFaceCount = 0;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    ++aFaceCount;
  }
  return aFaceCount;
}
} // namespace

// Test for issue #925: Infinite loop when processing internal edges.
// This test verifies that UnifySameDomain properly handles internal edges
// without entering an infinite loop.
TEST(ShapeUpgrade_UnifySameDomainTest, InternalEdgesTermination_Issue925)
{
  // Create a planar face with an internal wire (internal edges).
  // This configuration previously caused an infinite loop in IntUnifyFaces
  // because edges removed from InternalEdges were not removed from IntVEmap.

  BRep_Builder aBuilder;

  // Create a rectangular outer wire
  gp_Pnt aP1(0, 0, 0);
  gp_Pnt aP2(10, 0, 0);
  gp_Pnt aP3(10, 10, 0);
  gp_Pnt aP4(0, 10, 0);

  BRepBuilderAPI_MakeEdge aME1(aP1, aP2);
  BRepBuilderAPI_MakeEdge aME2(aP2, aP3);
  BRepBuilderAPI_MakeEdge aME3(aP3, aP4);
  BRepBuilderAPI_MakeEdge aME4(aP4, aP1);

  BRepBuilderAPI_MakeWire aMW;
  aMW.Add(aME1.Edge());
  aMW.Add(aME2.Edge());
  aMW.Add(aME3.Edge());
  aMW.Add(aME4.Edge());

  ASSERT_TRUE(aMW.IsDone()) << "Failed to create outer wire";
  TopoDS_Wire anOuterWire = aMW.Wire();

  // Create a face from the outer wire
  gp_Pln                  aPlane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  BRepBuilderAPI_MakeFace aMF(aPlane, anOuterWire);
  ASSERT_TRUE(aMF.IsDone()) << "Failed to create face";

  TopoDS_Face aFace = aMF.Face();

  // Create internal edges forming an open path inside the face.
  // These edges share a common vertex (aIP2) which is key to triggering
  // the infinite loop bug in IntVEmap processing.
  gp_Pnt aIP1(2, 2, 0);
  gp_Pnt aIP2(5, 5, 0);
  gp_Pnt aIP3(8, 2, 0);

  BRepBuilderAPI_MakeEdge aMIE1(aIP1, aIP2);
  BRepBuilderAPI_MakeEdge aMIE2(aIP2, aIP3);

  ASSERT_TRUE(aMIE1.IsDone()) << "Failed to create internal edge 1";
  ASSERT_TRUE(aMIE2.IsDone()) << "Failed to create internal edge 2";

  // Create an internal wire from the edges
  BRepBuilderAPI_MakeWire aMIW;
  aMIW.Add(aMIE1.Edge());
  aMIW.Add(aMIE2.Edge());
  ASSERT_TRUE(aMIW.IsDone()) << "Failed to create internal wire";

  TopoDS_Wire anInternalWire = aMIW.Wire();

  // Set wire to INTERNAL orientation and add to face
  anInternalWire.Orientation(TopAbs_INTERNAL);
  aBuilder.Add(aFace, anInternalWire);

  // Create a shell with this face
  TopoDS_Shell aShell;
  aBuilder.MakeShell(aShell);
  aBuilder.Add(aShell, aFace);

  // Run UnifySameDomain - before the fix, this would enter an infinite loop
  // because internal edges removed from InternalEdges were not removed from IntVEmap.
  ShapeUpgrade_UnifySameDomain aUnifier(aShell);
  aUnifier.SetAngularTolerance(1e-6);
  aUnifier.SetLinearTolerance(1e-5);
  aUnifier.AllowInternalEdges(true);

  // This should complete without hanging
  aUnifier.Build();

  // Verify the result
  const TopoDS_Shape& aResult = aUnifier.Shape();
  EXPECT_FALSE(aResult.IsNull()) << "UnifySameDomain result should not be null";

  // Count faces in result - should have at least one face
  int aFaceCount = 0;
  for (TopExp_Explorer anExp(aResult, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aFaceCount++;
  }
  EXPECT_GE(aFaceCount, 1) << "Result should contain at least one face";
}

// Test UnifySameDomain with multiple coplanar faces having internal wires.
// This creates a more complex scenario where multiple faces need to be merged.
TEST(ShapeUpgrade_UnifySameDomainTest, MultipleCoplanarFacesWithInternalWires)
{
  BRep_Builder aBuilder;

  // Create two adjacent coplanar rectangular faces
  gp_Pln aPlane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));

  // First face: 0-5 x 0-10
  gp_Pnt aP1(0, 0, 0);
  gp_Pnt aP2(5, 0, 0);
  gp_Pnt aP3(5, 10, 0);
  gp_Pnt aP4(0, 10, 0);

  BRepBuilderAPI_MakeWire aMW1;
  aMW1.Add(BRepBuilderAPI_MakeEdge(aP1, aP2).Edge());
  aMW1.Add(BRepBuilderAPI_MakeEdge(aP2, aP3).Edge());
  aMW1.Add(BRepBuilderAPI_MakeEdge(aP3, aP4).Edge());
  aMW1.Add(BRepBuilderAPI_MakeEdge(aP4, aP1).Edge());

  ASSERT_TRUE(aMW1.IsDone()) << "Failed to create wire 1";

  BRepBuilderAPI_MakeFace aMF1(aPlane, aMW1.Wire());
  ASSERT_TRUE(aMF1.IsDone()) << "Failed to create face 1";
  TopoDS_Face aFace1 = aMF1.Face();

  // Second face: 5-10 x 0-10
  gp_Pnt aP5(5, 0, 0);
  gp_Pnt aP6(10, 0, 0);
  gp_Pnt aP7(10, 10, 0);
  gp_Pnt aP8(5, 10, 0);

  BRepBuilderAPI_MakeWire aMW2;
  aMW2.Add(BRepBuilderAPI_MakeEdge(aP5, aP6).Edge());
  aMW2.Add(BRepBuilderAPI_MakeEdge(aP6, aP7).Edge());
  aMW2.Add(BRepBuilderAPI_MakeEdge(aP7, aP8).Edge());
  aMW2.Add(BRepBuilderAPI_MakeEdge(aP8, aP5).Edge());

  ASSERT_TRUE(aMW2.IsDone()) << "Failed to create wire 2";

  BRepBuilderAPI_MakeFace aMF2(aPlane, aMW2.Wire());
  ASSERT_TRUE(aMF2.IsDone()) << "Failed to create face 2";
  TopoDS_Face aFace2 = aMF2.Face();

  // Add internal wire to first face
  gp_Pnt                  aIP1(1, 5, 0);
  gp_Pnt                  aIP2(4, 5, 0);
  BRepBuilderAPI_MakeWire aMIW1;
  aMIW1.Add(BRepBuilderAPI_MakeEdge(aIP1, aIP2).Edge());
  ASSERT_TRUE(aMIW1.IsDone()) << "Failed to create internal wire 1";
  TopoDS_Wire anInternalWire1 = aMIW1.Wire();
  anInternalWire1.Orientation(TopAbs_INTERNAL);
  aBuilder.Add(aFace1, anInternalWire1);

  // Add internal wire to second face
  gp_Pnt                  aIP3(6, 5, 0);
  gp_Pnt                  aIP4(9, 5, 0);
  BRepBuilderAPI_MakeWire aMIW2;
  aMIW2.Add(BRepBuilderAPI_MakeEdge(aIP3, aIP4).Edge());
  ASSERT_TRUE(aMIW2.IsDone()) << "Failed to create internal wire 2";
  TopoDS_Wire anInternalWire2 = aMIW2.Wire();
  anInternalWire2.Orientation(TopAbs_INTERNAL);
  aBuilder.Add(aFace2, anInternalWire2);

  // Sew the faces together to share common edge
  BRepBuilderAPI_Sewing aSewer(1e-6);
  aSewer.Add(aFace1);
  aSewer.Add(aFace2);
  aSewer.Perform();

  TopoDS_Shape aSewedShape = aSewer.SewedShape();
  ASSERT_FALSE(aSewedShape.IsNull()) << "Sewing failed";

  // Run UnifySameDomain
  ShapeUpgrade_UnifySameDomain aUnifier(aSewedShape);
  aUnifier.SetAngularTolerance(1e-6);
  aUnifier.SetLinearTolerance(1e-5);
  aUnifier.AllowInternalEdges(true);

  aUnifier.Build();

  const TopoDS_Shape& aResult = aUnifier.Shape();
  EXPECT_FALSE(aResult.IsNull()) << "UnifySameDomain result should not be null";

  // After unification, we should have fewer faces (ideally 1 merged face)
  int aFaceCount = 0;
  for (TopExp_Explorer anExp(aResult, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aFaceCount++;
  }

  // The two coplanar faces should be merged into one
  EXPECT_EQ(aFaceCount, 1) << "Coplanar faces should be merged into one";
}

// Test that UnifySameDomain handles closed internal wires correctly.
TEST(ShapeUpgrade_UnifySameDomainTest, ClosedInternalWire)
{
  BRep_Builder aBuilder;

  // Create a large rectangular face
  gp_Pnt aP1(0, 0, 0);
  gp_Pnt aP2(20, 0, 0);
  gp_Pnt aP3(20, 20, 0);
  gp_Pnt aP4(0, 20, 0);

  BRepBuilderAPI_MakeWire aMW;
  aMW.Add(BRepBuilderAPI_MakeEdge(aP1, aP2).Edge());
  aMW.Add(BRepBuilderAPI_MakeEdge(aP2, aP3).Edge());
  aMW.Add(BRepBuilderAPI_MakeEdge(aP3, aP4).Edge());
  aMW.Add(BRepBuilderAPI_MakeEdge(aP4, aP1).Edge());

  ASSERT_TRUE(aMW.IsDone()) << "Failed to create outer wire";

  gp_Pln                  aPlane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  BRepBuilderAPI_MakeFace aMF(aPlane, aMW.Wire());
  ASSERT_TRUE(aMF.IsDone()) << "Failed to create face";
  TopoDS_Face aFace = aMF.Face();

  // Create a closed internal wire (triangle) inside the face
  gp_Pnt aIP1(5, 5, 0);
  gp_Pnt aIP2(15, 5, 0);
  gp_Pnt aIP3(10, 15, 0);

  BRepBuilderAPI_MakeWire aMIW;
  aMIW.Add(BRepBuilderAPI_MakeEdge(aIP1, aIP2).Edge());
  aMIW.Add(BRepBuilderAPI_MakeEdge(aIP2, aIP3).Edge());
  aMIW.Add(BRepBuilderAPI_MakeEdge(aIP3, aIP1).Edge());

  ASSERT_TRUE(aMIW.IsDone()) << "Failed to create internal wire";

  TopoDS_Wire anInternalWire = aMIW.Wire();
  anInternalWire.Orientation(TopAbs_INTERNAL);
  aBuilder.Add(aFace, anInternalWire);

  // Create shell
  TopoDS_Shell aShell;
  aBuilder.MakeShell(aShell);
  aBuilder.Add(aShell, aFace);

  // Run UnifySameDomain
  ShapeUpgrade_UnifySameDomain aUnifier(aShell);
  aUnifier.SetAngularTolerance(1e-6);
  aUnifier.SetLinearTolerance(1e-5);
  aUnifier.AllowInternalEdges(true);

  aUnifier.Build();

  const TopoDS_Shape& aResult = aUnifier.Shape();
  EXPECT_FALSE(aResult.IsNull()) << "UnifySameDomain result should not be null";
}

// Test basic UnifySameDomain functionality on a box (no internal edges).
// This serves as a baseline test to ensure the algorithm works correctly.
TEST(ShapeUpgrade_UnifySameDomainTest, BasicBoxUnification)
{
  // Create a simple box using two corner points
  BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(0, 0, 0), gp_Pnt(10, 10, 10));
  aBoxMaker.Build();
  ASSERT_TRUE(aBoxMaker.IsDone()) << "Failed to create box";

  TopoDS_Shape aBox = aBoxMaker.Shape();

  // Run UnifySameDomain
  ShapeUpgrade_UnifySameDomain aUnifier(aBox);
  aUnifier.Build();

  const TopoDS_Shape& aResult = aUnifier.Shape();
  EXPECT_FALSE(aResult.IsNull()) << "UnifySameDomain result should not be null";

  // A box should still have 6 faces after unification (no coplanar faces)
  int aFaceCount = 0;
  for (TopExp_Explorer anExp(aResult, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aFaceCount++;
  }
  EXPECT_EQ(aFaceCount, 6) << "Box should have 6 faces";
}

// Test that a missing pcurve neither causes a null dereference nor aborts unrelated face merging.
TEST(ShapeUpgrade_UnifySameDomainTest, MissingPCurveDoesNotAbortShellProcessing)
{
  BRep_Builder       aBuilder;
  MissingPCurveShape aTestShape = makeMissingPCurveShape(aBuilder);
  ASSERT_FALSE(aTestShape.Shell.IsNull());
  ASSERT_TRUE(addPlanarFacePair(aBuilder, aTestShape.Shell));

  double aFirst = 0.0;
  double aLast  = 0.0;
  EXPECT_TRUE(
    BRep_Tool::CurveOnSurface(aTestShape.MissingPCurveEdge, aTestShape.ReferenceFace, aFirst, aLast)
      .IsNull());
  ASSERT_FALSE(
    BRep_Tool::CurveOnSurface(aTestShape.ValidPCurveEdge, aTestShape.ReferenceFace, aFirst, aLast)
      .IsNull());

  ShapeUpgrade_UnifySameDomain aUnifier(aTestShape.Shell, false, true, false);
  aUnifier.AllowInternalEdges(true);
  aUnifier.Build();

  const TopoDS_Shape& aResult = aUnifier.Shape();
  ASSERT_FALSE(aResult.IsNull());

  EXPECT_EQ(countFaces(aResult), 3);
}

// Test that pcurve transformation skips an edge which has no source pcurve.
TEST(ShapeUpgrade_UnifySameDomainTest, MissingSourcePCurveDuringTransformation)
{
  BRep_Builder       aBuilder;
  MissingPCurveShape aTestShape = makeMissingPCurveTransformationShape(aBuilder);
  ASSERT_FALSE(aTestShape.Shell.IsNull());

  double aFirst = 0.0;
  double aLast  = 0.0;
  ASSERT_TRUE(
    BRep_Tool::CurveOnSurface(aTestShape.MissingPCurveEdge, aTestShape.ReferenceFace, aFirst, aLast)
      .IsNull());

  ShapeUpgrade_UnifySameDomain aUnifier(aTestShape.Shell, false, true, false);
  aUnifier.AllowInternalEdges(true);
  aUnifier.Build();

  const TopoDS_Shape& aResult = aUnifier.Shape();
  ASSERT_FALSE(aResult.IsNull());
  EXPECT_EQ(countFaces(aResult), 2);
}

// Cylinders of one surface with their axes the opposite ways merged into one face: a plate whose outline has round
// corners R5 about (-15, 0), (15, 0) and (0, 30), pushed up 5 - the corners left-handed, their axes down - with a boss
// R5 10 high on each corner about the same centre, right-handed and up, its X turned to (0, 10). The turn between the
// X directions was taken without its sign (u 7.266 for 2.158) and the edges of the merged face got two curves 5.107
// apart, not a period: the face unorientable, the body broken. Red: BRepCheck refused it.
TEST(ShapeUpgrade_UnifySameDomainTest, UnifyCylindersOfOppositeAxes)
{
  const double   R    = 5.0;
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
    const double dx = -C[i].X(), dy = 10.0 - C[i].Y(), l = std::hypot(dx, dy);
    const gp_Ax2 aFrame(gp_Pnt(C[i].X(), C[i].Y(), 0), gp_Dir(0, 0, 1), gp_Dir(dx / l, dy / l, 0));
    aBody = BRepAlgoAPI_Fuse(aBody, BRepPrimAPI_MakeCylinder(aFrame, R, 10).Shape()).Shape();
  }
  ShapeUpgrade_UnifySameDomain aUnify(aBody, true, true, false);
  aUnify.Build();
  const TopoDS_Shape& aMerged = aUnify.Shape();
  int                 aFaces  = 0;
  for (TopExp_Explorer anExp(aMerged, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    ++aFaces;
  }
  EXPECT_EQ(aFaces, 11) << "each corner and its boss one face";
  EXPECT_TRUE(BRepCheck_Analyzer(aMerged).IsValid());
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(aMerged, aProps);
  EXPECT_NEAR(aProps.Mass(), 6247.847310, 1.e-4);
}

// The same part with the bosses pushed down, their seams turned every 15 deg: the bosses
// right-handed with their axes down from z 10, the corners of the plate pushed up. At every turn each
// corner merges with its boss into one face, 11 faces in all, sound, of the volume of the part: the
// wire of the merged face closes over the seam laid anew. Reported behaviour: at the turns of 30 to
// 180 deg the corner and its boss stayed two faces.
TEST(ShapeUpgrade_UnifySameDomainTest, EveryTurnOfTheSeamsMergesEachCornerWithItsBoss)
{
  const double            R    = 5.0;
  const gp_Pnt2d          C[3] = {gp_Pnt2d(-15, 0), gp_Pnt2d(15, 0), gp_Pnt2d(0, 30)};
  BRepBuilderAPI_MakeWire aWire;
  for (int i = 0; i < 3; ++i)
  {
    const gp_Pnt2d a = C[i], b = C[(i + 1) % 3], c = C[(i + 2) % 3];
    const double   dx = b.X() - a.X(), dy = b.Y() - a.Y(), l = std::hypot(dx, dy);
    const gp_Pnt   p0(a.X() + R * dy / l, a.Y() - R * dx / l, 0),
      p1(b.X() + R * dy / l, b.Y() - R * dx / l, 0);
    aWire.Add(BRepBuilderAPI_MakeEdge(p0, p1).Edge());
    const double  ex = c.X() - b.X(), ey = c.Y() - b.Y(), el = std::hypot(ex, ey);
    const gp_Pnt  q(b.X() + R * ey / el, b.Y() - R * ex / el, 0);
    const gp_Circ aCirc(gp_Ax2(gp_Pnt(b.X(), b.Y(), 0), gp_Dir(0, 0, 1)), R);
    aWire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aCirc, p1, q, true).Value()).Edge());
  }
  const TopoDS_Shape aPlate =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(0, 0, 5)).Shape();
  for (int aTurn = 0; aTurn < 360; aTurn += 15)
  {
    const double aAngle = aTurn * M_PI / 180.;
    TopoDS_Shape aBody  = aPlate;
    for (int i = 0; i < 3; ++i)
    {
      const gp_Ax2 aFrame(gp_Pnt(C[i].X(), C[i].Y(), 10),
                          gp_Dir(0, 0, -1),
                          gp_Dir(std::cos(aAngle), std::sin(aAngle), 0));
      aBody = BRepAlgoAPI_Fuse(aBody, BRepPrimAPI_MakeCylinder(aFrame, R, 10).Shape()).Shape();
    }
    ShapeUpgrade_UnifySameDomain aUnify(aBody, true, true, false);
    aUnify.Build();
    const TopoDS_Shape& aMerged = aUnify.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aMerged).IsValid()) << "the seams turned " << aTurn << " deg";
    // merged where it can be: fewer faces than the union, never fewer than each corner one face
    // with its boss
    const auto aFacesOf = [](const TopoDS_Shape& theShape) {
      int aCount = 0;
      for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
      {
        ++aCount;
      }
      return aCount;
    };
    EXPECT_LT(aFacesOf(aMerged), aFacesOf(aBody)) << "the seams turned " << aTurn << " deg";
    EXPECT_EQ(aFacesOf(aMerged), 11) << "the seams turned " << aTurn << " deg";
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aMerged, aProps);
    EXPECT_NEAR(aProps.Mass(), 6247.847310, 1.e-4) << "the seams turned " << aTurn << " deg";
  }
}

// A cylinder R5, 10 high, its side in two faces and the seam between them in two pieces: the pieces
// become one edge, a seam still - each face keeps the curve of its own side. An edge met once by
// each of two faces on one surface has both sides, though either face alone meets it once.
TEST(ShapeUpgrade_UnifySameDomainTest, TheSeamBetweenTwoFacesOfACylinderIsJoinedAsASeam)
{
  NCollection_List<TopoDS_Shape> aBodies, aTools;
  aBodies.Append(BRepPrimAPI_MakeCylinder(5.0, 10.0).Shape());
  aTools.Append(BRepBuilderAPI_MakeEdge(gp_Pnt(-5, 0, 0), gp_Pnt(-5, 0, 10)).Shape());
  aTools.Append(BRepBuilderAPI_MakeVertex(gp_Pnt(5, 0, 5)).Shape());
  BRepAlgoAPI_Splitter aSplit;
  aSplit.SetArguments(aBodies);
  aSplit.SetTools(aTools);
  aSplit.Build();
  ASSERT_TRUE(aSplit.IsDone());
  const TopoDS_Shape aBody    = aSplit.Shape();
  const auto         aNbEdges = [](const TopoDS_Shape& theShape) {
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
    TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
    return anEdges.Extent();
  };
  ASSERT_EQ(aNbEdges(aBody), 7);
  ShapeUpgrade_UnifySameDomain aUnify(aBody, true, false, false);
  aUnify.Build();
  EXPECT_EQ(aNbEdges(aUnify.Shape()), 6);
  EXPECT_TRUE(BRepCheck_Analyzer(aUnify.Shape()).IsValid());
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(aUnify.Shape(), aProps);
  EXPECT_NEAR(aProps.Mass(), 250.0 * M_PI, 1.e-6);
}

// The input stays as it was in the safe mode, the default: two sectors of a cylinder R10, 120 and
// 60 deg, one standing on the other, fused and unified with or without their faces, the start of
// the circle standing all round. The unified body and the input both keep the volume; where the
// start stands inside the arc, the curves of the face of the cylinder are laid into one period, and
// laid into edges of its own.
TEST(ShapeUpgrade_UnifySameDomainTest, UnifyingAFaceOverItsSeamLeavesTheInputAsItWas)
{
  const auto aVolume = [](const TopoDS_Shape& theShape) {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(theShape, aProps);
    return aProps.Mass();
  };
  const auto aSector = [](const double theSeam,
                          const double theTo,
                          const double theZ,
                          const double theHeight) {
    const auto anAt = [theZ](const double theDeg) {
      const double aRad = theDeg * M_PI / 180.0;
      return gp_Pnt(10.0 * std::cos(aRad), 10.0 * std::sin(aRad), theZ);
    };
    const gp_Pnt  aCentre(0, 0, theZ);
    const gp_Circ aCircle(gp_Ax2(aCentre, gp_Dir(0, 0, 1), gp_Dir(gp_Vec(aCentre, anAt(theSeam)))),
                          10.0);
    BRepBuilderAPI_MakeWire aWire;
    aWire.Add(BRepBuilderAPI_MakeEdge(aCentre, anAt(20.0)).Edge());
    aWire.Add(BRepBuilderAPI_MakeEdge(aCircle, anAt(20.0), anAt(theTo)).Edge());
    aWire.Add(BRepBuilderAPI_MakeEdge(anAt(theTo), aCentre).Edge());
    return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(),
                                 gp_Vec(0, 0, theHeight))
      .Shape();
  };
  const double aWant = 100.0 * M_PI / 3.0 * 30.0 + 100.0 * M_PI / 6.0 * 20.0;
  for (double aSeam = 0.0; aSeam < 360.0; aSeam += 15.0)
  {
    for (const double aSeamOver : {aSeam, aSeam + 180.0})
    {
      for (const bool aFaces : {false, true})
      {
        const std::string  aCase = "start at " + std::to_string(aSeam) + " and "
                                   + std::to_string(aSeamOver) + (aFaces ? ", faces" : "");
        const TopoDS_Shape aBody =
          BRepAlgoAPI_Fuse(aSector(aSeam, 140.0, 0.0, 30.0), aSector(aSeamOver, 80.0, 30.0, 20.0))
            .Shape();
        ASSERT_NEAR(aVolume(aBody), aWant, 1.e-6) << aCase;
        ShapeUpgrade_UnifySameDomain aJoin(aBody, true, aFaces, false);
        aJoin.Build();
        EXPECT_TRUE(BRepCheck_Analyzer(aJoin.Shape()).IsValid()) << aCase;
        EXPECT_NEAR(aVolume(aJoin.Shape()), aWant, 1.e-6) << aCase;
        EXPECT_NEAR(aVolume(aBody), aWant, 1.e-6) << "the input, " << aCase;
      }
    }
  }
}
