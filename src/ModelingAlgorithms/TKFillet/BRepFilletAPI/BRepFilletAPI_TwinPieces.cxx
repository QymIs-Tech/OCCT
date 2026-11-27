// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.


#include <BRepFilletAPI_TwinPieces.hxx>

#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom2d_Curve.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_Map.hxx>
#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>

#include <vector>

namespace
{
using EdgeFaces =
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>;

//! the largest distance two poles of one surface and its copy may stand apart, mm
constexpr double THE_SAME_POLE = 1.0e-12;

//! Whether two B-spline surfaces are one: the same degrees, knots, weights and poles.
bool AreOneSurface(const occ::handle<Geom_Surface>& theOne, const occ::handle<Geom_Surface>& theOther)
{
  if (theOne == theOther)
  {
    return true;
  }
  const occ::handle<Geom_BSplineSurface> anA = occ::down_cast<Geom_BSplineSurface>(theOne);
  const occ::handle<Geom_BSplineSurface> aB  = occ::down_cast<Geom_BSplineSurface>(theOther);
  if (anA.IsNull() || aB.IsNull() || anA->UDegree() != aB->UDegree() || anA->VDegree() != aB->VDegree()
      || anA->NbUPoles() != aB->NbUPoles() || anA->NbVPoles() != aB->NbVPoles()
      || anA->NbUKnots() != aB->NbUKnots() || anA->NbVKnots() != aB->NbVKnots()
      || anA->IsURational() != aB->IsURational() || anA->IsVRational() != aB->IsVRational())
  {
    return false;
  }
  for (int i = 1; i <= anA->NbUKnots(); ++i)
  {
    if (anA->UKnot(i) != aB->UKnot(i) || anA->UMultiplicity(i) != aB->UMultiplicity(i))
    {
      return false;
    }
  }
  for (int i = 1; i <= anA->NbVKnots(); ++i)
  {
    if (anA->VKnot(i) != aB->VKnot(i) || anA->VMultiplicity(i) != aB->VMultiplicity(i))
    {
      return false;
    }
  }
  for (int i = 1; i <= anA->NbUPoles(); ++i)
  {
    for (int j = 1; j <= anA->NbVPoles(); ++j)
    {
      if (anA->Pole(i, j).Distance(aB->Pole(i, j)) > THE_SAME_POLE || anA->Weight(i, j) != aB->Weight(i, j))
      {
        return false;
      }
    }
  }
  return true;
}

//! The one wire of theFace, or a null wire where it has more or none.
TopoDS_Wire OnlyWire(const TopoDS_Face& theFace)
{
  TopoDS_Wire aWire;
  int         aCount = 0;
  for (TopoDS_Iterator anIt(theFace); anIt.More(); anIt.Next())
  {
    if (anIt.Value().ShapeType() == TopAbs_WIRE)
    {
      aWire = TopoDS::Wire(anIt.Value());
      ++aCount;
    }
  }
  return aCount == 1 ? aWire : TopoDS_Wire();
}

//! An edge given a curve on the surface of a face joined: taken off again where the join is
//! refused.
struct Added
{
  TopoDS_Edge Edge;
  TopoDS_Face Face;
};

//! Each curve of theAdded taken off its edge.
void TakeOff(const std::vector<Added>& theAdded)
{
  BRep_Builder aB;
  for (const Added& anAdded : theAdded)
  {
    aB.UpdateEdge(anAdded.Edge, occ::handle<Geom2d_Curve>(), anAdded.Face, BRep_Tool::Tolerance(anAdded.Edge));
  }
}

//! theFace and theTwin, of one surface, joined into one face on the surface of theTwin across
//! their edges in common, the edges of theFace given their curves on it (put in theAdded); a null
//! face, nothing given, where they share no edge, a face holds a seam or a degenerated edge, the
//! edges left are not one loop through vertices of two edges each, or the face joined is not
//! sound.
TopoDS_Face Joined(const TopoDS_Face& theFace, const TopoDS_Face& theTwin, std::vector<Added>& theAdded)
{
  const TopoDS_Wire aWire = OnlyWire(theFace), aTwinWire = OnlyWire(theTwin);
  if (aWire.IsNull() || aTwinWire.IsNull() || theFace.Orientation() != theTwin.Orientation())
  {
    return TopoDS_Face();
  }
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aTwinEdges, aCommon;
  for (TopExp_Explorer anE(aTwinWire, TopAbs_EDGE); anE.More(); anE.Next())
  {
    aTwinEdges.Add(anE.Current());
  }
  // the edges of both but those in common, each as its own face orients it, with the curve on the
  // surface it brings
  struct Side
  {
    TopoDS_Edge               Edge;
    bool                      OfTwin = false;
    occ::handle<Geom2d_Curve> OnSurface;
    double                    First = 0.0, Last = 0.0;
  };
  std::vector<Side> aSides;
  for (const TopoDS_Face& aF : {theFace, theTwin})
  {
    for (TopExp_Explorer anE(aF, TopAbs_EDGE); anE.More(); anE.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anE.Current());
      if (BRep_Tool::Degenerated(anEdge) || BRep_Tool::IsClosed(anEdge, aF))
      {
        return TopoDS_Face();
      }
    }
  }
  for (TopExp_Explorer anE(aWire, TopAbs_EDGE); anE.More(); anE.Next())
  {
    if (aTwinEdges.Contains(anE.Current()))
    {
      aCommon.Add(anE.Current());
    }
  }
  if (aCommon.IsEmpty())
  {
    return TopoDS_Face();
  }
  for (const TopoDS_Face& aF : {theFace, theTwin})
  {
    for (TopExp_Explorer anE(aF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); anE.More(); anE.Next())
    {
      if (aCommon.Contains(anE.Current()))
      {
        continue;
      }
      Side aSide;
      aSide.Edge      = TopoDS::Edge(anE.Current());
      aSide.OfTwin    = aF.IsSame(theTwin);
      aSide.OnSurface = BRep_Tool::CurveOnSurface(aSide.Edge, aF, aSide.First, aSide.Last);
      if (aSide.OnSurface.IsNull())
      {
        return TopoDS_Face();
      }
      aSides.push_back(aSide);
    }
  }
  // one loop through vertices of two edges each: no vertex starts two of them
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aStarts;
  for (const Side& aSide : aSides)
  {
    if (!aStarts.Add(TopExp::FirstVertex(aSide.Edge, true)))
    {
      return TopoDS_Face();
    }
  }
  // each edge starts where the one before it ends
  std::vector<Side> aLoop;
  aLoop.push_back(aSides.front());
  std::vector<bool> isUsed(aSides.size(), false);
  isUsed[0] = true;
  while (aLoop.size() < aSides.size())
  {
    const TopoDS_Vertex anEnd  = TopExp::LastVertex(aLoop.back().Edge, true);
    bool                isNext = false;
    for (size_t i = 0; i < aSides.size() && !isNext; ++i)
    {
      if (!isUsed[i] && TopExp::FirstVertex(aSides[i].Edge, true).IsSame(anEnd))
      {
        isUsed[i] = true;
        aLoop.push_back(aSides[i]);
        isNext = true;
      }
    }
    if (!isNext)
    {
      return TopoDS_Face();
    }
  }
  if (!TopExp::LastVertex(aLoop.back().Edge, true).IsSame(TopExp::FirstVertex(aLoop.front().Edge, true)))
  {
    return TopoDS_Face();
  }
  BRep_Builder    aB;
  TopLoc_Location aLocation;
  const occ::handle<Geom_Surface>& aSurface = BRep_Tool::Surface(theTwin, aLocation);
  TopoDS_Face                      aJoined;
  aB.MakeFace(aJoined, aSurface, aLocation, BRep_Tool::Tolerance(theTwin));
  TopoDS_Wire aJoinedWire;
  aB.MakeWire(aJoinedWire);
  std::vector<Added> anAdded;
  for (const Side& aSide : aLoop)
  {
    // an edge of the twin holds its curve on that surface already; an edge of the face is given
    // its curve on the copy: one parameterisation
    if (!aSide.OfTwin)
    {
      aB.UpdateEdge(aSide.Edge, aSide.OnSurface, aJoined, BRep_Tool::Tolerance(aSide.Edge));
      aB.Range(aSide.Edge, aJoined, aSide.First, aSide.Last);
      anAdded.push_back({aSide.Edge, aJoined});
    }
    aB.Add(aJoinedWire, aSide.Edge);
  }
  aJoinedWire.Closed(true);
  aB.Add(aJoined, aJoinedWire);
  aJoined.Orientation(theTwin.Orientation());
  if (!BRepCheck_Analyzer(aJoined).IsValid())
  {
    TakeOff(anAdded);
    return TopoDS_Face();
  }
  theAdded.insert(theAdded.end(), anAdded.begin(), anAdded.end());
  return aJoined;
}
} // namespace

bool BRepFilletAPI_TwinPieces::Join(const TopoDS_Shape&                   theShape,
                                    const NCollection_List<TopoDS_Shape>& theStripes,
                                    TopoDS_Shape&                         theResult,
                                    BRepFilletAPI_G2Corner::Images&       theImages)
{
  std::vector<Added> anAdded;
  try
  {
    OCC_CATCH_SIGNALS
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aStripes;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theStripes); anIt.More(); anIt.Next())
    {
      aStripes.Add(anIt.Value());
    }
    EdgeFaces anEdgeFaces;
    TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
    occ::handle<BRepTools_ReShape>                         aReShape = new BRepTools_ReShape();
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aTaken;
    BRepFilletAPI_G2Corner::Images                         anImages;
    for (TopExp_Explorer anF(theShape, TopAbs_FACE); anF.More(); anF.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(anF.Current());
      if (!aStripes.Contains(aFace) || aTaken.Contains(aFace) || BRepCheck_Analyzer(aFace).IsValid())
      {
        continue;
      }
      const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(aFace);
      TopoDS_Face                     aDone;
      for (TopExp_Explorer anE(aFace, TopAbs_EDGE); anE.More() && aDone.IsNull(); anE.Next())
      {
        const NCollection_List<TopoDS_Shape>* aBeside = anEdgeFaces.Seek(anE.Current());
        if (aBeside == nullptr)
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(*aBeside); anIt.More() && aDone.IsNull(); anIt.Next())
        {
          const TopoDS_Face& aTwin = TopoDS::Face(anIt.Value());
          if (aTwin.IsSame(aFace) || !aStripes.Contains(aTwin) || aTaken.Contains(aTwin)
              || !AreOneSurface(aSurface, BRep_Tool::Surface(aTwin)))
          {
            continue;
          }
          const TopoDS_Face aJoined = Joined(aFace, aTwin, anAdded);
          if (aJoined.IsNull())
          {
            continue;
          }
          aReShape->Replace(aTwin, aJoined);
          aReShape->Remove(aFace);
          aTaken.Add(aFace);
          aTaken.Add(aTwin);
          NCollection_List<TopoDS_Shape> anOne;
          anOne.Append(aJoined);
          anImages.Bind(aFace, anOne);
          anImages.Bind(aTwin, anOne);
          aDone = aJoined;
        }
      }
    }
    if (anImages.IsEmpty())
    {
      return false;
    }
    const TopoDS_Shape aJoinedShape = aReShape->Apply(theShape);
    if (!BRepCheck_Analyzer(aJoinedShape).IsValid())
    {
      TakeOff(anAdded);
      return false;
    }
    theResult = aJoinedShape;
    for (BRepFilletAPI_G2Corner::Images::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      theImages.Bind(anIt.Key(), anIt.Value());
    }
    return true;
  }
  catch (const Standard_Failure&)
  {
    TakeOff(anAdded);
    return false;
  }
}
