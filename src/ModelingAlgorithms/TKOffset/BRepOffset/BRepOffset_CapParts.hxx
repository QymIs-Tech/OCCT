// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BRepOffset_CapParts_HeaderFile
#define _BRepOffset_CapParts_HeaderFile

#include <BRepTools_History.hxx>
#include <Message_ProgressRange.hxx>
#include <NCollection_DynamicArray.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <Standard_DefineAlloc.hxx>
#include <Standard_Handle.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_ShapeMapHasher.hxx>

//! Cuts a body opened at its caps into parts whose every cap has the material on one side.
//!
//! The thick solid trims the faces it offsets by a cap from one side of the cap. A cap meets the
//! body along falling edges, where the walls beside it go down into the material (the outline of
//! the top of a plate), and along rising ones, where they go up from it (the foot of a boss
//! standing on the plate). A cap of both is no boundary of one side of the body: the plate lies
//! under it and the boss over it. The surface of the cap, carried on into the body under its rising
//! edges, cuts the body there: the plate and the boss are each a body with a cap of falling edges
//! only, and the walls of the body are the walls of its parts together.
//!
//! A wall may also curve up from the cap tangent to it (the rounded foot of a boss). The surface of
//! the cap would shave the wall there to nothing, so the body is cut along such an edge normal to
//! the cap: the wall keeps its whole thickness up to the edge and ends in a rim normal to the cap.
class BRepOffset_CapParts
{
public:
  DEFINE_STANDARD_ALLOC

  using ShapeList = NCollection_List<TopoDS_Shape>;
  using ShapeMap  = NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>;

  //! Caps joined along the edges they share, and how they meet the rest of the body.
  struct Group
  {
    ShapeList Caps;
    ShapeList Rising;        //!< the concave edges, the body goes up from them
    ShapeList Tangent;       //!< the edges a face tangent to the cap goes on from, not down
    int       NbConvex  = 0; //!< the convex edges with the rest of the body
    int       NbConcave = 0; //!< the concave ones
    int       NbFalling = 0; //!< the edges the body goes down from, along a tangent face too
  };

  //! A part of the body and its caps: the pieces of the caps of the body and of the cuts.
  struct Part
  {
    TopoDS_Shape                   Source; //!< the part as the cuts left it
    TopoDS_Shape                   Body;   //!< the part with its caps on one surface united
    ShapeList                      Caps;
    occ::handle<BRepTools_History> History; //!< from the source to the body
  };

  //! A face cutting the body.
  struct Cut
  {
    TopoDS_Shape Face;
    TopoDS_Shape Cap;              //!< the cap of the body it is made for
    bool         IsNormal = false; //!< normal to the cap along a tangent edge, or else the surface
                                   //!< of the cap carried on
  };

  using Cuts = NCollection_DynamicArray<Cut>;

  //! Returns the groups of the caps <theCaps> of the body <theShape>. The body still holds them.
  Standard_EXPORT static NCollection_DynamicArray<Group> Groups(const TopoDS_Shape& theShape,
                                                                const ShapeMap&     theCaps);

  //! Cuts <theShape> along the rising and the tangent edges of the groups <theGroups>.
  //! Returns false where no parts are found: a cut does not part the body, a part holds no cap, or
  //! a cut runs on smoothly into a face which is no cap.
  Standard_EXPORT bool Perform(const TopoDS_Shape&                    theShape,
                               const ShapeMap&                        theCaps,
                               const NCollection_DynamicArray<Group>& theGroups,
                               const Message_ProgressRange&           theRange);

  const NCollection_DynamicArray<Part>& Parts() const { return myParts; }

  //! The faces of the cuts between the parts, as they are in the sources of the parts.
  const Cuts& Between() const { return myBetween; }

  //! The history from the body to the sources of its parts. A shape two parts share may be gone
  //! from the body of one of them and stand in the other, so each part keeps the rest of it.
  const occ::handle<BRepTools_History>& History() const { return myHistory; }

private:
  bool cut(const TopoDS_Shape&          theShape,
           const ShapeMap&              theCaps,
           const Cuts&                  theTools,
           const ShapeMap&              theRising,
           const ShapeMap&              theTangent,
           Cuts&                        theAtEdges,
           bool&                        theAreAllAtEdges,
           const Message_ProgressRange& theRange);

  NCollection_DynamicArray<Part> myParts;
  Cuts                           myBetween;
  occ::handle<BRepTools_History> myHistory;
};

#endif // _BRepOffset_CapParts_HeaderFile
