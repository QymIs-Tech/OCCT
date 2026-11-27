// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.


#ifndef _BRepFilletAPI_TwinPieces_HeaderFile
#define _BRepFilletAPI_TwinPieces_HeaderFile

#include <BRepFilletAPI_G2Corner.hxx>
#include <NCollection_List.hxx>
#include <TopoDS_Shape.hxx>

//! THE PIECES OF ONE STRIPE ON ONE SURFACE JOINED WHERE THE CUT BETWEEN THEM LEAVES ONE UNSOUND: a
//! surface datum whose side passes from a face to another is cut in two at the section where the
//! contact crosses their edge, the piece after on a copy of the surface. Where the contact meets
//! that edge at a right angle, the section of a rolling ball through the point of crossing leaves
//! it along the edge, as the cut of the piece off the face does: the two meet at no angle and the
//! check reads the wire of that piece as crossing itself (feet R0.5 under an edge R3 kept on its
//! surface, the plate's side and the boss wall: a gap of y^2/12 between the two, 2.5e-3 mm 1 mm
//! up). Joined into one face on the one surface, the side's boundary turns from the contact on
//! the face to the cut there at a right angle.
class BRepFilletAPI_TwinPieces
{
public:
  //! theShape with each face of theStripes (the faces of the blends) the check refuses joined with a face of theStripes
  //! beside it on the same surface, into theResult, the faces joined bound in theImages to the face
  //! they became; false, theResult and theImages untouched, where no face is joined or the result
  //! is not sound.
  Standard_EXPORT static bool Join(const TopoDS_Shape&                   theShape,
                                   const NCollection_List<TopoDS_Shape>& theStripes,
                                   TopoDS_Shape&                         theResult,
                                   BRepFilletAPI_G2Corner::Images&       theImages);
};

#endif // _BRepFilletAPI_TwinPieces_HeaderFile
