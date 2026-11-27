// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <BRepFilletAPI_LipKeptOnItsEdge.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools_History.hxx>
#include <BRep_Tool.hxx>
#include <ChFi3d.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_Map.hxx>
#include <Precision.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Ax2.hxx>
#include <gp_Pln.hxx>

#include <algorithm>
#include <cmath>
#include <vector>

namespace
{
//! The share of the volume of the model of the lip the body may differ from it by inside the box
//! the pieces reach: the differences of coinciding boxes come out empty (0) on the plate.
constexpr double THE_MODEL_SHARE = 1.e-9;

//! The frame of the lip: the origin at the end of the spine on the deep part, t along the spine
//! toward the lip, u across the top away from the front, n out of the top; a point is At(x, y, z)
//! with the top at z = 0 and the front at y = 0, whatever the placement or the mirror.
struct LipFrame
{
  gp_Pnt O;
  gp_Vec t;
  gp_Vec u;
  gp_Vec n;

  gp_Pnt At(const double x, const double y, const double z) const
  {
    return O.Translated(t * x + u * y + n * z);
  }
};

//! What the edge of a section is: a segment, or an arc through its middle point.
enum class SegKind
{
  Line,
  Arc
};

//! An edge of a section: from, (the middle of an arc), to.
struct Seg
{
  gp_Pnt  From;
  gp_Pnt  Mid;
  gp_Pnt  To;
  SegKind Kind;
};

Seg LineOf(const gp_Pnt& theFrom, const gp_Pnt& theTo)
{
  return {theFrom, theFrom, theTo, SegKind::Line};
}

Seg ArcOf(const gp_Pnt& theFrom, const gp_Pnt& theMid, const gp_Pnt& theTo)
{
  return {theFrom, theMid, theTo, SegKind::Arc};
}

//! The plane face bounded by theSegs in turn; null where they make no face.
TopoDS_Face SectionOf(const std::vector<Seg>& theSegs)
{
  BRepBuilderAPI_MakeWire aWire;
  for (const Seg& aSeg : theSegs)
  {
    if (aSeg.From.Distance(aSeg.To) <= Precision::Confusion())
    {
      return TopoDS_Face();
    }
    if (aSeg.Kind == SegKind::Arc)
    {
      GC_MakeArcOfCircle anArc(aSeg.From, aSeg.Mid, aSeg.To);
      if (!anArc.IsDone())
      {
        return TopoDS_Face();
      }
      aWire.Add(BRepBuilderAPI_MakeEdge(anArc.Value()).Edge());
    }
    else
    {
      aWire.Add(BRepBuilderAPI_MakeEdge(aSeg.From, aSeg.To).Edge());
    }
    if (!aWire.IsDone())
    {
      return TopoDS_Face();
    }
  }
  BRepBuilderAPI_MakeFace aFace(aWire.Wire(), true);
  return aFace.IsDone() ? aFace.Face() : TopoDS_Face();
}

//! The prism of theSection along theAlong; null where none.
TopoDS_Shape PrismOf(const TopoDS_Face& theSection, const gp_Vec& theAlong)
{
  if (theSection.IsNull())
  {
    return TopoDS_Shape();
  }
  BRepPrimAPI_MakePrism aPrism(theSection, theAlong);
  return aPrism.IsDone() ? aPrism.Shape() : TopoDS_Shape();
}

//! The block x0..x1 by y0..y1 by z0..z1 in theFrame.
TopoDS_Shape BlockOf(const LipFrame& theFrame,
                     const double    x0,
                     const double    x1,
                     const double    y0,
                     const double    y1,
                     const double    z0,
                     const double    z1)
{
  return PrismOf(SectionOf({LineOf(theFrame.At(x0, y0, z0), theFrame.At(x0, y1, z0)),
                            LineOf(theFrame.At(x0, y1, z0), theFrame.At(x0, y1, z1)),
                            LineOf(theFrame.At(x0, y1, z1), theFrame.At(x0, y0, z1)),
                            LineOf(theFrame.At(x0, y0, z1), theFrame.At(x0, y0, z0))}),
                 theFrame.t * (x1 - x0));
}

//! The volume of theShape, mm^3.
double VolumeOf(const TopoDS_Shape& theShape)
{
  GProp_GProps aG;
  BRepGProp::VolumeProperties(theShape, aG);
  return aG.Mass();
}

//! theShape less theTool; null where the cut fails.
TopoDS_Shape CutOf(const TopoDS_Shape& theShape, const TopoDS_Shape& theTool)
{
  if (theShape.IsNull() || theTool.IsNull())
  {
    return TopoDS_Shape();
  }
  BRepAlgoAPI_Cut aCut(theShape, theTool);
  return aCut.IsDone() && !aCut.HasErrors() ? aCut.Shape() : TopoDS_Shape();
}

//! The outward normal of a plane face; false for a face that is no plane.
bool PlaneOut(const TopoDS_Face& theFace, gp_Dir& theOut)
{
  BRepAdaptor_Surface aS(theFace, false);
  if (aS.GetType() != GeomAbs_Plane)
  {
    return false;
  }
  const gp_Pln aPln = aS.Plane();
  theOut            = aPln.Axis().Direction();
  if (!aPln.Direct())
  {
    theOut.Reverse();
  }
  if (theFace.Orientation() == TopAbs_REVERSED)
  {
    theOut.Reverse();
  }
  return true;
}

//! The lip found on the faces of the spine: its frame, the length of the spine, where the step
//! stands along it, the width and the depth of the lip.
struct LipFound
{
  LipFrame Frame;
  double   Length;
  double   Step;
  double   Width;
  double   Depth;
};

//! THE LIP ON ONE FACE OF THE SPINE: on theTop, an edge E along the spine at a distance w in (0, R)
//! from it, from a point inside the spine (the step) to its end; the face beyond E gives the depth
//! of the lip. False where theTop holds no such edge or more than one.
bool FindLip(const NCollection_IndexedDataMap<TopoDS_Shape,
                                              NCollection_List<TopoDS_Shape>,
                                              TopTools_ShapeMapHasher>& theE2F,
             const TopoDS_Edge&                                         theSpine,
             const TopoDS_Face&                                         theTop,
             const TopoDS_Face&                                         theFront,
             const double                                               theR,
             LipFound&                                                  theFound)
{
  const double      aTol = Precision::Confusion();
  BRepAdaptor_Curve aSp(theSpine);
  const gp_Pnt      aP0 = aSp.Value(aSp.FirstParameter());
  const gp_Pnt      aP1 = aSp.Value(aSp.LastParameter());
  const double      aL  = aP0.Distance(aP1);
  gp_Dir            aTopOut, aFrontOut;
  if (aL <= aTol || !PlaneOut(theTop, aTopOut) || !PlaneOut(theFront, aFrontOut))
  {
    return false;
  }
  const gp_Vec aDir(aP0, aP1);
  const gp_Vec anAlong = aDir / aL;
  const gp_Vec anAcross(aFrontOut.Reversed());
  int          aCount = 0;
  for (TopExp_Explorer anExp(theTop, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
    BRepAdaptor_Curve  aCurve(anE);
    if (anE.IsSame(theSpine) || aCurve.GetType() != GeomAbs_Line
        || !aCurve.Line().Direction().IsParallel(gp_Dir(anAlong), Precision::Angular()))
    {
      continue;
    }
    const gp_Pnt aV0 = BRep_Tool::Pnt(TopExp::FirstVertex(anE));
    const gp_Pnt aV1 = BRep_Tool::Pnt(TopExp::LastVertex(anE));
    const double w   = gp_Vec(aP0, aV0).Dot(anAcross);
    if (w <= aTol || w >= theR - aTol)
    {
      continue;
    }
    const double aLo = std::min(gp_Vec(aP0, aV0).Dot(anAlong), gp_Vec(aP0, aV1).Dot(anAlong));
    const double aHi = std::max(gp_Vec(aP0, aV0).Dot(anAlong), gp_Vec(aP0, aV1).Dot(anAlong));
    LipFound     aFound;
    if (std::abs(aHi - aL) <= aTol && aLo > aTol && aLo < aL - aTol)
    {
      aFound.Frame = {aP0, anAlong, anAcross, gp_Vec(aTopOut)};
      aFound.Step  = aLo;
    }
    else if (std::abs(aLo) <= aTol && aHi > aTol && aHi < aL - aTol)
    {
      aFound.Frame = {aP1, anAlong.Reversed(), anAcross, gp_Vec(aTopOut)};
      aFound.Step  = aL - aHi;
    }
    else
    {
      continue;
    }
    // the face beyond E: the back of the lip, as deep as its lowest vertex
    if (!theE2F.Contains(anE) || theE2F.FindFromKey(anE).Extent() != 2)
    {
      return false;
    }
    const TopoDS_Shape& aBack = theE2F.FindFromKey(anE).First().IsSame(theTop)
                                  ? theE2F.FindFromKey(anE).Last()
                                  : theE2F.FindFromKey(anE).First();
    double aDepth = 0.0;
    for (TopExp_Explorer aV(aBack, TopAbs_VERTEX); aV.More(); aV.Next())
    {
      aDepth = std::max(
        aDepth,
        -gp_Vec(aFound.Frame.O, BRep_Tool::Pnt(TopoDS::Vertex(aV.Current()))).Dot(aFound.Frame.n));
    }
    aFound.Length = aL;
    aFound.Width  = w;
    aFound.Depth  = aDepth;
    theFound      = aFound;
    ++aCount;
  }
  return aCount == 1;
}
} // namespace

//=================================================================================================

bool BRepFilletAPI_LipKeptOnItsEdge::Lay(const TopoDS_Shape&      theBody,
                                         const TopoDS_Edge&       theSpine,
                                         const double             theRadius,
                                         BRepFilletAPI_LaidShape& theLaid)
{
  const double R    = theRadius;
  const double aTol = Precision::Confusion();
  if (theBody.IsNull() || theSpine.IsNull() || R <= aTol
      || BRepAdaptor_Curve(theSpine).GetType() != GeomAbs_Line)
  {
    return false;
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anE2F;
  TopExp::MapShapesAndUniqueAncestors(theBody, TopAbs_EDGE, TopAbs_FACE, anE2F);
  if (!anE2F.Contains(theSpine) || anE2F.FindFromKey(theSpine).Extent() != 2)
  {
    return false;
  }
  const TopoDS_Face aF1 = TopoDS::Face(anE2F.FindFromKey(theSpine).First());
  const TopoDS_Face aF2 = TopoDS::Face(anE2F.FindFromKey(theSpine).Last());
  gp_Dir            aN1, aN2;
  if (!PlaneOut(aF1, aN1) || !PlaneOut(aF2, aN2)
      || std::abs(gp_Vec(aN1).Dot(gp_Vec(aN2))) > Precision::Angular()
      || ChFi3d::DefineConnectType(theSpine, aF1, aF2, aTol, false) != ChFiDS_Convex)
  {
    return false;
  }
  // the lip on one face of the spine, not on both
  LipFound   aLip1, aLip2;
  const bool isOn1 = FindLip(anE2F, theSpine, aF1, aF2, R, aLip1);
  const bool isOn2 = FindLip(anE2F, theSpine, aF2, aF1, R, aLip2);
  if (isOn1 == isOn2)
  {
    return false;
  }
  const LipFound& aLip = isOn1 ? aLip1 : aLip2;
  const LipFrame& aFr  = aLip.Frame;
  const double    w    = aLip.Width;
  const double    aLs  = aLip.Length;
  const double    xs   = aLip.Step;
  const double    d    = std::min(aLip.Depth, R);
  // the ball on the lip: its centre R - s below the top, the kink R - w past the step
  const double s  = std::sqrt(R * R - (R - w) * (R - w));
  const double xk = xs + (R - w);
  const double a  = std::asin(1.0 - w / R);
  // the turn cuts the back of the lip; the plate beyond its foot stays inside the balls
  if (xk >= aLs - aTol || d <= aTol
      || (d < R - aTol && (R - w) * (R - w) + (R - d) * (R - d) > R * R))
  {
    return false;
  }
  // THE BODY INSIDE THE BOX THE PIECES REACH IS THE MODEL OF THE LIP: the corner R x R along the
  // spine, less the step w across and d deep past xs
  const double       m      = R;
  const TopoDS_Shape aBox   = BlockOf(aFr, -m, aLs + m, -m, R, -R, R);
  const TopoDS_Shape aModel = CutOf(BlockOf(aFr, 0.0, aLs, 0.0, R, -R, 0.0),
                                    BlockOf(aFr, xs, aLs + m, w, R + m, -d, m));
  if (aBox.IsNull() || aModel.IsNull())
  {
    return false;
  }
  BRepAlgoAPI_Common aHeld(theBody, aBox);
  if (!aHeld.IsDone() || aHeld.HasErrors())
  {
    return false;
  }
  const double       aModelVolume = VolumeOf(aModel);
  const TopoDS_Shape anOver       = CutOf(aHeld.Shape(), aModel);
  const TopoDS_Shape anUnder      = CutOf(aModel, aHeld.Shape());
  if (anOver.IsNull() || anUnder.IsNull()
      || std::abs(VolumeOf(anOver)) > THE_MODEL_SHARE * aModelVolume
      || std::abs(VolumeOf(anUnder)) > THE_MODEL_SHARE * aModelVolume)
  {
    return false;
  }
  // the pieces: past the ends by R, below the front by R, above the top by R; the turn and the
  // kink end halfway between the lip's edge and the line of the centres, short of the point the
  // horn torus pinches to (no body there: the step)
  const double y0 = -m;
  const double zt = m;
  const double ym = 0.5 * (w + R);
  const double h  = R * std::sqrt(0.5);
  // the deep part: the corner less the quarter disc about the line of the centres
  const TopoDS_Shape aDeep = PrismOf(
    SectionOf({LineOf(aFr.At(-m, y0, -R), aFr.At(-m, 0.0, -R)),
               ArcOf(aFr.At(-m, 0.0, -R), aFr.At(-m, R - h, -R + h), aFr.At(-m, R, 0.0)),
               LineOf(aFr.At(-m, R, 0.0), aFr.At(-m, R, zt)),
               LineOf(aFr.At(-m, R, zt), aFr.At(-m, y0, zt)),
               LineOf(aFr.At(-m, y0, zt), aFr.At(-m, y0, -R))}),
    aFr.t * (xs + m));
  // along the lip: the centres R - s below the top, from the kink on
  const TopoDS_Shape anAlong = PrismOf(
    SectionOf({LineOf(aFr.At(xk, y0, -s), aFr.At(xk, 0.0, -s)),
               ArcOf(aFr.At(xk, 0.0, -s), aFr.At(xk, R - h, -s + h), aFr.At(xk, R, R - s)),
               LineOf(aFr.At(xk, R, R - s), aFr.At(xk, R, zt)),
               LineOf(aFr.At(xk, R, zt), aFr.At(xk, y0, zt)),
               LineOf(aFr.At(xk, y0, zt), aFr.At(xk, y0, -s))}),
    aFr.t * (aLs + m - xk));
  // the turn about the line of the step's edge through its point on the line of the centres:
  // the wedge turned by a less the horn torus the ball sweeps
  const gp_Dir       anAxis(gp_Vec(aFr.n.Reversed()).Crossed(aFr.t));
  const TopoDS_Face  aWedgeSection = SectionOf({LineOf(aFr.At(xs, y0, 0.0), aFr.At(xs, y0, -R)),
                                                LineOf(aFr.At(xs, y0, -R), aFr.At(xs, ym, -R)),
                                                LineOf(aFr.At(xs, ym, -R), aFr.At(xs, ym, 0.0)),
                                                LineOf(aFr.At(xs, ym, 0.0), aFr.At(xs, y0, 0.0))});
  if (aWedgeSection.IsNull() || aDeep.IsNull() || anAlong.IsNull())
  {
    return false;
  }
  BRepPrimAPI_MakeRevol aWedge(aWedgeSection, gp_Ax1(aFr.At(xs, 0.0, 0.0), anAxis), a);
  BRepPrimAPI_MakeTorus aTorus(gp_Ax2(aFr.At(xs, R, 0.0), anAxis, gp_Dir(aFr.n.Reversed())), R, R, a);
  aTorus.Build();
  if (!aWedge.IsDone() || !aTorus.IsDone())
  {
    return false;
  }
  const TopoDS_Shape aTurn = CutOf(aWedge.Shape(), aTorus.Shape());
  // the kink: from the step's edge to the centre at the kink and up, less the ball there
  const TopoDS_Shape aKink =
    CutOf(PrismOf(SectionOf({LineOf(aFr.At(xs, y0, 0.0), aFr.At(xk, y0, -s)),
                             LineOf(aFr.At(xk, y0, -s), aFr.At(xk, y0, zt)),
                             LineOf(aFr.At(xk, y0, zt), aFr.At(xs, y0, zt)),
                             LineOf(aFr.At(xs, y0, zt), aFr.At(xs, y0, 0.0))}),
                  aFr.u * (ym - y0)),
          BRepPrimAPI_MakeSphere(aFr.At(xk, R, -s), R).Shape());
  if (aTurn.IsNull() || aKink.IsNull())
  {
    return false;
  }
  NCollection_List<TopoDS_Shape> anArgs, aTools;
  anArgs.Append(theBody);
  for (const TopoDS_Shape& aPiece : {aDeep, aTurn, aKink, anAlong})
  {
    aTools.Append(aPiece);
  }
  BRepAlgoAPI_Cut aCut;
  aCut.SetArguments(anArgs);
  aCut.SetTools(aTools);
  aCut.Build();
  if (!aCut.IsDone() || aCut.HasErrors())
  {
    return false;
  }
  // the coplanar pieces merged across the seams between the pieces alone: every edge of the body
  // and its images is kept, so two faces of the body coplanar across an edge of their own stay two
  // (a body split at z 7.1 had its front and its end merged across that edge)
  ShapeUpgrade_UnifySameDomain aFaces(aCut.Shape(), false, true, true);
  for (TopExp_Explorer anEdge(theBody, TopAbs_EDGE); anEdge.More(); anEdge.Next())
  {
    if (aCut.IsDeleted(anEdge.Current()))
    {
      continue;
    }
    const NCollection_List<TopoDS_Shape>& anImages = aCut.Modified(anEdge.Current());
    if (anImages.IsEmpty())
    {
      aFaces.KeepShape(anEdge.Current());
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      aFaces.KeepShape(anIt.Value());
    }
  }
  aFaces.Build();
  const TopoDS_Shape aShape  = aFaces.Shape();
  int                aSolids = 0;
  int                aShells = 0;
  for (TopExp_Explorer anExp(aShape, TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    ++aSolids;
  }
  for (TopExp_Explorer anExp(aShape, TopAbs_SHELL); anExp.More(); anExp.Next())
  {
    ++aShells;
  }
  if (aSolids != 1 || aShells != 1 || !BRepCheck_Analyzer(aShape).IsValid())
  {
    return false;
  }
  // the result takes off what the pieces hold of the body, no more and no less: a boolean that
  // dropped a thin piece or kept a sliver (a lip nearly as wide as the radius) is not laid
  {
    const auto aVolume = [](const TopoDS_Shape& theShape) {
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(theShape, aProps);
      return aProps.Mass();
    };
    double aTaken = 0.0;
    for (const TopoDS_Shape& aPiece : {aDeep, aTurn, aKink, anAlong})
    {
      BRepAlgoAPI_Common aHeld(theBody, aPiece);
      if (!aHeld.IsDone() || aHeld.HasErrors())
      {
        return false;
      }
      aTaken += aVolume(aHeld.Shape());
    }
    const double aBody = aVolume(theBody);
    if (std::abs(aBody - aVolume(aShape) - aTaken) > THE_MODEL_SHARE * std::abs(aBody))
    {
      return false;
    }
  }
  // the history: each face of the body through the cut and the merge; the spine generates the
  // faces made of the round faces of the pieces
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResult;
  TopExp::MapShapes(aShape, TopAbs_FACE, aResult);
  const occ::handle<BRepTools_History> aMerged = aFaces.History();
  const auto imagesOf = [&](const TopoDS_Shape& theOf) {
    NCollection_List<TopoDS_Shape> aCutOf, anImages;
    if (!aCut.IsDeleted(theOf))
    {
      aCutOf = aCut.Modified(theOf);
      if (aCutOf.IsEmpty())
      {
        aCutOf.Append(theOf);
      }
    }
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
    for (NCollection_List<TopoDS_Shape>::Iterator aM(aCutOf); aM.More(); aM.Next())
    {
      NCollection_List<TopoDS_Shape> aFinal;
      if (!aMerged->IsRemoved(aM.Value()))
      {
        aFinal = aMerged->Modified(aM.Value());
        if (aFinal.IsEmpty())
        {
          aFinal.Append(aM.Value());
        }
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aF(aFinal); aF.More(); aF.Next())
      {
        if (aResult.Contains(aF.Value()) && aSeen.Add(aF.Value()))
        {
          anImages.Append(aF.Value());
        }
      }
    }
    return anImages;
  };
  NCollection_List<TopoDS_Shape>                         aRound;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRoundSeen;
  for (const TopoDS_Shape& aPiece : {aDeep, aTurn, aKink, anAlong})
  {
    for (TopExp_Explorer anExp(aPiece, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      if (BRepAdaptor_Surface(TopoDS::Face(anExp.Current()), false).GetType() != GeomAbs_Plane)
      {
        const NCollection_List<TopoDS_Shape> anImages = imagesOf(anExp.Current());
        for (NCollection_List<TopoDS_Shape>::Iterator anI(anImages); anI.More(); anI.Next())
        {
          if (aRoundSeen.Add(anI.Value()))
          {
            aRound.Append(anI.Value());
          }
        }
      }
    }
  }
  if (aRound.IsEmpty())
  {
    return false;
  }
  theLaid.Lay(aShape);
  for (TopExp_Explorer anExp(theBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (!theLaid.IsBound(anExp.Current()))
    {
      theLaid.Bind(anExp.Current(), imagesOf(anExp.Current()));
    }
  }
  theLaid.Bind(theSpine, aRound);
  return true;
}
