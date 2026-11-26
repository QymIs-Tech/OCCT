// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef ChFi3d_FaceTools_HeaderFile
#define ChFi3d_FaceTools_HeaderFile

#include <NCollection_DataMap.hxx>
#include <TopAbs_State.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Shape.hxx>

#include <memory>

class BRepAdaptor_Surface;
class BRepTopAdaptor_FClass2d;
class TopoDS_Face;
class gp_Pnt2d;

//! THE TOOLS OF THE FACES OF ONE BUILD, made once a face: its UV bounds, read for every bounded
//! adaptor of it (rounding every top edge of a plate of 8 x 8 pockets read them 223 237 times, 261
//! with the tools kept), and its classifier of points in its parameters. Held by the builder and
//! emptied where a build begins, so builds on threads of their own share nothing. A face is kept
//! with its orientation.
class ChFi3d_FaceTools
{
public:
  //! Every tool forgotten, and their count with them.
  Standard_EXPORT void Clear();

  //! theSurface laid on theFace bounded by the face's restriction, its bounds read once a face.
  Standard_EXPORT void InitBounded(BRepAdaptor_Surface& theSurface, const TopoDS_Face& theFace);

  //! The state of the point theUV of theFace, by the classifier of the face made once.
  Standard_EXPORT TopAbs_State StateOn(const TopoDS_Face& theFace, const gp_Pnt2d& theUV);

  //! How many bounds and classifiers were made since the tools were made or emptied.
  int Made() const { return myMade; }

private:
  struct Entry
  {
    //! The classifier of the face as it is oriented forward [0] and reversed [1]: the key of the
    //! map holds a face whatever its orientation.
    std::shared_ptr<BRepTopAdaptor_FClass2d> Classifier[2];
    bool                                     HasBounds = false;
    double                                   U1 = 0.0, U2 = 0.0, V1 = 0.0, V2 = 0.0;
  };

  //! The tools of theFace, made empty where it has none yet.
  Entry& Of(const TopoDS_Face& theFace);

  NCollection_DataMap<TopoDS_Shape, Entry, TopTools_ShapeMapHasher> myEntries;
  int                                                               myMade = 0;
};

#endif
