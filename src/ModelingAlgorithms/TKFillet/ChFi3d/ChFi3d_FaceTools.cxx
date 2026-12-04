// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <ChFi3d_FaceTools.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <BRepTopAdaptor_TopolTool.hxx>
#include <BRep_Tool.hxx>
#include <Geom_Surface.hxx>
#include <Precision.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt2d.hxx>

void ChFi3d_FaceTools::Clear()
{
  myEntries.Clear();
  myMade         = 0;
  myEdgesIndexed = 0;
}

ChFi3d_FaceTools::Entry& ChFi3d_FaceTools::Of(const TopoDS_Face& theFace)
{
  if (Entry* aKnown = myEntries.ChangeSeek(theFace))
  {
    return *aKnown;
  }
  return *myEntries.Bound(theFace, Entry());
}

void ChFi3d_FaceTools::InitBounded(BRepAdaptor_Surface& theSurface, const TopoDS_Face& theFace)
{
  Entry& anEntry = Of(theFace);
  if (!anEntry.HasBounds)
  {
    BRepTools::UVBounds(theFace, anEntry.U1, anEntry.U2, anEntry.V1, anEntry.V2);
    anEntry.HasBounds = true;
    ++myMade;
  }
  theSurface.Initialize(theFace, false);
  TopLoc_Location                  aLocation;
  const occ::handle<Geom_Surface>& aSurface = BRep_Tool::Surface(theFace, aLocation);
  if (!aSurface.IsNull())
  {
    theSurface
      .Load(aSurface, anEntry.U1, anEntry.U2, anEntry.V1, anEntry.V2, aLocation.Transformation());
  }
}

TopAbs_State ChFi3d_FaceTools::StateOn(const TopoDS_Face& theFace, const gp_Pnt2d& theUV)
{
  Entry&                                    anEntry = Of(theFace);
  std::shared_ptr<BRepTopAdaptor_FClass2d>& aClassifier =
    anEntry.Classifier[theFace.Orientation() == TopAbs_REVERSED ? 1 : 0];
  if (!aClassifier)
  {
    aClassifier = std::make_shared<BRepTopAdaptor_FClass2d>(theFace, Precision::Confusion());
    ++myMade;
  }
  return aClassifier->Perform(theUV, false);
}

const ChFi3d_FaceTools::EdgeIndex* ChFi3d_FaceTools::IndexOf(const TopoDS_Face& theFace)
{
  const TopAbs_Orientation anOr = theFace.Orientation();
  if (anOr != TopAbs_FORWARD && anOr != TopAbs_REVERSED)
  {
    return nullptr;
  }
  std::shared_ptr<EdgeIndex>& anIndex = Of(theFace).Index[anOr == TopAbs_REVERSED ? 1 : 0];
  if (anIndex)
  {
    return anIndex.get();
  }
  anIndex = std::make_shared<EdgeIndex>();
  // the edges as the explorer of the face oriented so meets them, each with its distinct ends read
  // as ChFi3d_cherche_element reads them
  for (TopExp_Explorer anExp(theFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    const int          aPlace = static_cast<int>(anIndex->Edges.size());
    anIndex->Edges.push_back(anEdge);
    if (!anIndex->Met.IsBound(anEdge))
    {
      anIndex->Met.Bind(anEdge, anEdge.Orientation());
    }
    TopoDS_Vertex aDistinct[3];
    int           aNb = 0;
    for (TopExp_Explorer aV(anEdge, TopAbs_VERTEX); aV.More() && aNb < 3; aV.Next())
    {
      bool isSeen = false;
      for (int k = 0; k < aNb; ++k)
      {
        isSeen = isSeen || aDistinct[k].IsSame(aV.Current());
      }
      if (!isSeen)
      {
        aDistinct[aNb++] = TopoDS::Vertex(aV.Current());
      }
    }
    if (aNb == 2)
    {
      anIndex->First.push_back(aDistinct[0]);
      anIndex->Last.push_back(aDistinct[1]);
      for (int k = 0; k < 2; ++k)
      {
        std::vector<int>* aList = anIndex->AtVertex.ChangeSeek(aDistinct[k]);
        if (aList == nullptr)
        {
          aList = anIndex->AtVertex.Bound(aDistinct[k], std::vector<int>());
        }
        aList->push_back(aPlace);
      }
    }
    else
    {
      anIndex->First.push_back(TopoDS_Vertex());
      anIndex->Last.push_back(TopoDS_Vertex());
    }
  }
  myEdgesIndexed += static_cast<int>(anIndex->Edges.size());
  return anIndex.get();
}

ChFi3d_FaceTools::Seen ChFi3d_FaceTools::EdgeAt(const TopoDS_Face&   theFace,
                                                const TopoDS_Vertex& theVertex,
                                                const TopoDS_Edge&   theBut,
                                                TopoDS_Edge&         theEdge,
                                                TopoDS_Vertex&       theOther)
{
  const EdgeIndex* anIndex = IndexOf(theFace);
  if (anIndex == nullptr)
  {
    return Seen::Unindexed;
  }
  const std::vector<int>* aList = anIndex->AtVertex.Seek(theVertex);
  if (aList == nullptr)
  {
    return Seen::Absent;
  }
  // the places ascend: the first edge met that is not theBut, as the walk of the face finds it
  for (const int aPlace : *aList)
  {
    const size_t       anAt   = static_cast<size_t>(aPlace);
    const TopoDS_Edge& anEdge = anIndex->Edges[anAt];
    if (anEdge.IsSame(theBut))
    {
      continue;
    }
    theOther = anIndex->First[anAt].IsSame(theVertex) ? anIndex->Last[anAt] : anIndex->First[anAt];
    theEdge  = anEdge;
    return Seen::Found;
  }
  return Seen::Absent;
}

ChFi3d_FaceTools::Seen ChFi3d_FaceTools::OrientationIn(const TopoDS_Face&  theFace,
                                                       const TopoDS_Edge&  theEdge,
                                                       TopAbs_Orientation& theOrientation)
{
  const EdgeIndex* anIndex = IndexOf(theFace);
  if (anIndex == nullptr)
  {
    return Seen::Unindexed;
  }
  const TopAbs_Orientation* aMet = anIndex->Met.Seek(theEdge);
  if (aMet == nullptr)
  {
    return Seen::Absent;
  }
  theOrientation = *aMet;
  return Seen::Found;
}

const occ::handle<BRepTopAdaptor_TopolTool>& ChFi3d_FaceTools::TopolTool(
  const occ::handle<BRepAdaptor_Surface>& theSurface)
{
  const TopoDS_Face&       aFace   = theSurface->Face();
  const TopAbs_Orientation anOr    = aFace.Orientation();
  Entry&                   anEntry = Of(aFace);
  // the tool holds the adaptor it is initialized on: a copy of its own, as the adaptor handed is
  // laid on another face for the next edge of the spine
  const auto aMade = [&]() {
    occ::handle<BRepTopAdaptor_TopolTool> aTool    = new BRepTopAdaptor_TopolTool();
    const occ::handle<Adaptor3d_Surface>  aSurface = new BRepAdaptor_Surface(*theSurface);
    aTool->Initialize(aSurface);
    ++myMade;
    return aTool;
  };
  if (anOr != TopAbs_FORWARD && anOr != TopAbs_REVERSED)
  {
    anEntry.Other = aMade();
    return anEntry.Other;
  }
  occ::handle<BRepTopAdaptor_TopolTool>& aTool = anEntry.Tool[anOr == TopAbs_REVERSED ? 1 : 0];
  if (aTool.IsNull())
  {
    aTool = aMade();
  }
  return aTool;
}
