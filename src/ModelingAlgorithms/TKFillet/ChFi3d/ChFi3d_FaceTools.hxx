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
#include <Standard_Handle.hxx>
#include <TopAbs_Orientation.hxx>
#include <TopAbs_State.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>

#include <memory>
#include <vector>

class BRepAdaptor_Surface;
class BRepTopAdaptor_FClass2d;
class BRepTopAdaptor_TopolTool;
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

  //! What a lookup in the index of the edges of a face found.
  enum class Seen
  {
    //! The face holds what was asked.
    Found,
    //! The face holds nothing of what was asked.
    Absent,
    //! The face is neither forward nor reversed: no index is kept for it, the caller reads the
    //! face.
    Unindexed
  };

  //! THE EDGE OF theFace OTHER THAN theBut WITH theVertex AT ONE OF ITS TWO ENDS, and its other
  //! end: the first such edge a TopExp_Explorer of the face meets, as ChFi3d_cherche_element walks
  //! it, read off an index of the face made once (the top face of a grid of 20 x 20 pockets held
  //! 1604 edges, walked whole at every end of every stripe).
  Standard_EXPORT Seen EdgeAt(const TopoDS_Face&   theFace,
                              const TopoDS_Vertex& theVertex,
                              const TopoDS_Edge&   theBut,
                              TopoDS_Edge&         theEdge,
                              TopoDS_Vertex&       theOther);

  //! The orientation theEdge has where a TopExp_Explorer of theFace meets it first, as
  //! ChFi3d::ConcaveSide walks the face, read off the same index.
  Standard_EXPORT Seen OrientationIn(const TopoDS_Face&  theFace,
                                     const TopoDS_Edge&  theEdge,
                                     TopAbs_Orientation& theOrientation);

  //! THE TOPOLOGICAL TOOL OF THE FACE OF theSurface (a bounded adaptor laid by InitBounded), made
  //! once a face with its orientation, on a copy of the adaptor of its own (the adaptor handed is
  //! laid on other faces after): a stripe on a face of 1604 edges makes the arcs of all of them at
  //! each of its edges otherwise. Both sides of a stripe on one face share the one tool. A face
  //! neither forward nor reversed gets a tool of its own each time. Its user does not initialize it
  //! again: a tool to set on another surface is a tool of its own.
  Standard_EXPORT const occ::handle<BRepTopAdaptor_TopolTool>& TopolTool(
    const occ::handle<BRepAdaptor_Surface>& theSurface);

  //! How many edges the indexes of faces read: once a face and orientation, however often asked.
  int EdgesIndexed() const { return myEdgesIndexed; }

private:
  //! The edges of a face as an explorer of it meets them, oriented as it hands them.
  struct EdgeIndex
  {
    std::vector<TopoDS_Edge> Edges;
    //! The two distinct ends of each edge met, null for an edge of another count of ends.
    std::vector<TopoDS_Vertex> First, Last;
    //! The places in Edges of the edges with two ends, one of them the vertex, ascending.
    NCollection_DataMap<TopoDS_Shape, std::vector<int>, TopTools_ShapeMapHasher> AtVertex;
    //! The orientation each edge is met with first.
    NCollection_DataMap<TopoDS_Shape, TopAbs_Orientation, TopTools_ShapeMapHasher> Met;
  };

  //! The index of theFace as oriented, made on the first ask; null for a face neither forward nor
  //! reversed.
  const EdgeIndex* IndexOf(const TopoDS_Face& theFace);

  struct Entry
  {
    //! The classifier of the face as it is oriented forward [0] and reversed [1]: the key of the
    //! map holds a face whatever its orientation.
    std::shared_ptr<BRepTopAdaptor_FClass2d> Classifier[2];
    //! The index of the edges of the face oriented forward [0] and reversed [1].
    std::shared_ptr<EdgeIndex> Index[2];
    //! The topological tool of the face oriented forward [0] and reversed [1].
    occ::handle<BRepTopAdaptor_TopolTool> Tool[2];
    //! A tool made for a face of another orientation, kept while its user holds it.
    occ::handle<BRepTopAdaptor_TopolTool>    Other;
    bool                                     HasBounds = false;
    double                                   U1 = 0.0, U2 = 0.0, V1 = 0.0, V2 = 0.0;
  };

  //! The tools of theFace, made empty where it has none yet.
  Entry& Of(const TopoDS_Face& theFace);

  NCollection_DataMap<TopoDS_Shape, Entry, TopTools_ShapeMapHasher> myEntries;
  int                                                               myMade = 0;
  int                                                               myEdgesIndexed = 0;
};

#endif
