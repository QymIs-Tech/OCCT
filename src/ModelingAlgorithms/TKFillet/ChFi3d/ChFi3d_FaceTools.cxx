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
#include <BRep_Tool.hxx>
#include <Geom_Surface.hxx>
#include <Precision.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt2d.hxx>

void ChFi3d_FaceTools::Clear()
{
  myEntries.Clear();
  myMade = 0;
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
