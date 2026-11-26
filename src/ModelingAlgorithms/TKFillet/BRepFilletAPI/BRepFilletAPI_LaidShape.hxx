// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BRepFilletAPI_LaidShape_HeaderFile
#define _BRepFilletAPI_LaidShape_HeaderFile

#include <NCollection_DataMap.hxx>
#include <NCollection_List.hxx>
#include <Standard.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Shape.hxx>

//! A FILLET LAID OTHERWISE THAN BY THE WALK OF THE BLENDS, where the walk refuses it: the shape,
//! and for each face, edge and vertex of the body the faces of the shape made of it or standing
//! for it (BRepFilletAPI_RoundedBox, the corner of two mitres composed by a common).
class BRepFilletAPI_LaidShape
{
public:
  DEFINE_STANDARD_ALLOC

  //! Whether a shape is laid.
  bool IsLaid() const { return !myShape.IsNull(); }

  //! The shape laid.
  const TopoDS_Shape& Shape() const { return myShape; }

  //! The faces of the shape laid for theShape of the body; empty for one with none.
  const NCollection_List<TopoDS_Shape>& Images(const TopoDS_Shape& theShape) const
  {
    const NCollection_List<TopoDS_Shape>* anImages = myImages.Seek(theShape);
    return anImages != nullptr ? *anImages : myNone;
  }

  //! theShape laid, its history to come.
  void Lay(const TopoDS_Shape& theShape)
  {
    myShape = theShape;
    myImages.Clear();
  }

  //! theImages the faces of the shape laid for theShape of the body.
  void Bind(const TopoDS_Shape& theShape, const NCollection_List<TopoDS_Shape>& theImages)
  {
    myImages.Bind(theShape, theImages);
  }

  //! Whether theShape of the body has its images bound.
  bool IsBound(const TopoDS_Shape& theShape) const { return myImages.IsBound(theShape); }

  //! Nothing laid.
  void Clear()
  {
    myShape.Nullify();
    myImages.Clear();
  }

private:
  TopoDS_Shape myShape;
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                                 myImages;
  NCollection_List<TopoDS_Shape> myNone;
};

#endif
