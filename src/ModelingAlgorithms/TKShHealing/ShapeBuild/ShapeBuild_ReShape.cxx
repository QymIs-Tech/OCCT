// Copyright (c) 1999-2014 OPEN CASCADE SAS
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

//    abv 28.04.99 S4137: adding method Apply for work on all types of shapes

#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <ShapeBuild_Edge.hxx>
#include <ShapeBuild_ReShape.hxx>
#include <ShapeExtend.hxx>
#include <Standard_Type.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>

IMPLEMENT_STANDARD_RTTIEXT(ShapeBuild_ReShape, BRepTools_ReShape)

//=================================================================================================

ShapeBuild_ReShape::ShapeBuild_ReShape() = default;

//=================================================================================================

TopoDS_Shape ShapeBuild_ReShape::Apply(const TopoDS_Shape&    shape,
                                       const TopAbs_ShapeEnum until,
                                       const int              buildmode)
{
  if (shape.IsNull())
  {
    return shape;
  }
  TopoDS_Shape newsh;
  if (Status(shape, newsh, false) != 0)
  {
    return newsh;
  }

  TopAbs_ShapeEnum st = shape.ShapeType();
  if (st == until)
  {
    return newsh; // critere d arret
  }

  int modif = 0;
  if (st == TopAbs_COMPOUND || st == TopAbs_COMPSOLID)
  {
    BRep_Builder    B;
    TopoDS_Compound C;
    B.MakeCompound(C);
    for (TopoDS_Iterator it(shape); it.More(); it.Next())
    {
      const TopoDS_Shape& sh   = it.Value();
      int                 stat = Status(sh, newsh, false);
      if (stat != 0)
      {
        modif = 1;
      }
      if (stat >= 0)
      {
        B.Add(C, newsh);
      }
    }
    if (modif == 0)
    {
      return shape;
    }
    return C;
  }

  if (st == TopAbs_SOLID)
  {
    BRep_Builder    B;
    TopoDS_Compound C;
    B.MakeCompound(C);
    TopoDS_Solid S;
    B.MakeSolid(S);
    for (TopoDS_Iterator it(shape); it.More(); it.Next())
    {
      const TopoDS_Shape& sh = it.Value();
      newsh                  = Apply(sh, until, buildmode);
      if (newsh.IsNull())
      {
        modif = -1;
      }
      else if (newsh.ShapeType() != TopAbs_SHELL)
      {
        int nbsub = 0;
        for (TopExp_Explorer exh(newsh, TopAbs_SHELL); exh.More(); exh.Next())
        {
          const TopoDS_Shape& onesh = exh.Current();
          B.Add(S, onesh);
          nbsub++;
        }
        if (nbsub == 0)
        {
          modif = -1;
        }
        B.Add(C, newsh); // c est tout
      }
      else
      {
        if (modif == 0 && !sh.IsEqual(newsh))
        {
          modif = 1;
        }
        B.Add(C, newsh);
        B.Add(S, newsh);
      }
    }

    if ((modif < 0 && buildmode < 2) || (modif == 0 && buildmode < 1))
    {
      return C;
    }
    else
    {
      return S;
    }
  }

  if (st == TopAbs_SHELL)
  {
    BRep_Builder    B;
    TopoDS_Compound C;
    B.MakeCompound(C);
    TopoDS_Shell S;
    B.MakeShell(S);
    for (TopoDS_Iterator it(shape); it.More(); it.Next())
    {
      const TopoDS_Shape& sh = it.Value();
      newsh                  = Apply(sh, until, buildmode);
      if (newsh.IsNull())
      {
        modif = -1;
      }
      else if (newsh.ShapeType() != TopAbs_FACE)
      {
        int nbsub = 0;
        for (TopExp_Explorer exf(newsh, TopAbs_FACE); exf.More(); exf.Next())
        {
          const TopoDS_Shape& onesh = exf.Current();
          B.Add(S, onesh);
          nbsub++;
        }
        if (nbsub == 0)
        {
          modif = -1;
        }
        B.Add(C, newsh); // c est tout
      }
      else
      {
        if (modif == 0 && !sh.IsEqual(newsh))
        {
          modif = 1;
        }
        B.Add(C, newsh);
        B.Add(S, newsh);
      }
    }
    if ((modif < 0 && buildmode < 2) || (modif == 0 && buildmode < 1))
    {
      return C;
    }
    else
    {
      S.Closed(BRep_Tool::IsClosed(S));
      return S;
    }
  }
  std::cout << "BRepTools_ReShape::Apply NOT YET IMPLEMENTED" << '\n';
  return shape;
}

//=================================================================================================

TopoDS_Shape ShapeBuild_ReShape::Apply(const TopoDS_Shape&    theShape,
                                       const TopAbs_ShapeEnum theUntil)
{
  return applyImpl(theShape, theUntil, nullptr);
}

//=================================================================================================

//! Freezes the sub-shapes down to the given type, as they are when added to a copy of their parent.
static void freezeSubShapes(const TopoDS_Shape& theShape, const TopAbs_ShapeEnum theUntil)
{
  const TopAbs_ShapeEnum aType = theShape.ShapeType();
  if (aType >= theUntil || aType == TopAbs_VERTEX || aType == TopAbs_SHAPE)
  {
    return;
  }
  for (TopoDS_Iterator anIt(theShape, false, false); anIt.More(); anIt.Next())
  {
    freezeSubShapes(anIt.Value(), theUntil);
    anIt.Value().TShape()->Free(false);
  }
}

//=================================================================================================

//! Adds to a shape under construction the shape that replaces its sub-shape.
//! @return flags of ShapeExtend_Status to be set
static int addReplacement(TopoDS_Shape&          theResult,
                          const TopoDS_Shape&    theNewShape,
                          const TopAbs_ShapeEnum theOldType)
{
  BRep_Builder aBuilder;
  if (theResult.ShapeType() == TopAbs_COMPOUND || theNewShape.ShapeType() == theOldType)
  {
    // Fix for SAMTECH bug OCC322 about absence internal vertices after sewing
    aBuilder.Add(theResult, theNewShape);
    return 0;
  }
  int aStatus  = 0;
  int aNbItems = 0;
  for (TopoDS_Iterator aSubIt(theNewShape); aSubIt.More(); aSubIt.Next(), aNbItems++)
  {
    const TopoDS_Shape& aSubSh = aSubIt.Value();
    if (aSubSh.ShapeType() == theOldType)
    {
      aBuilder.Add(theResult, aSubSh);
    }
    else
    {
      aStatus |= ShapeExtend::EncodeStatus(ShapeExtend_FAIL1);
    }
  }
  if (!aNbItems)
  {
    aStatus |= ShapeExtend::EncodeStatus(ShapeExtend_FAIL1);
  }
  return aStatus;
}

//=================================================================================================

TopoDS_Shape ShapeBuild_ReShape::applyImpl(const TopoDS_Shape&    theShape,
                                           const TopAbs_ShapeEnum theUntil,
                                           const InFlight*        theInFlight)
{
  myStatus = ShapeExtend::EncodeStatus(ShapeExtend_OK);
  if (theShape.IsNull())
  {
    return theShape;
  }

  if (hasNoRequests())
  {
    freezeSubShapes(theShape, theUntil);
    return theShape;
  }

  // Apply direct replacement
  TopoDS_Shape aNewShape = Value(theShape);

  // If shape removed, return NULL
  if (aNewShape.IsNull())
  {
    myStatus = ShapeExtend::EncodeStatus(ShapeExtend_DONE2);
    return aNewShape;
  }

  // DFS cycle guard: if theShape is already being processed further up the call
  // stack, its replacement must be a compound that transitively contains it.
  // Return the direct replacement without descending to break the cycle.
  for (const InFlight* anUp = theInFlight; anUp != nullptr; anUp = anUp->Up)
  {
    if (anUp->Shape == theShape.TShape().get())
    {
      return aNewShape;
    }
  }
  const InFlight anInFlight{theShape.TShape().get(), theInFlight};

  // If shape was replaced, apply modifications to the result recursively.
  bool aConsLoc = ModeConsiderLocation();
  if ((aConsLoc && !aNewShape.IsPartner(theShape)) || (!aConsLoc && !aNewShape.IsSame(theShape)))
  {
    TopoDS_Shape aRes = applyImpl(aNewShape, theUntil, &anInFlight);
    myStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE1);
    return aRes;
  }

  TopAbs_ShapeEnum aST = theShape.ShapeType();
  if (aST >= theUntil)
  {
    return aNewShape; // stop criterion
  }
  if (aST == TopAbs_VERTEX || aST == TopAbs_SHAPE)
  {
    return theShape;
  }

  // The copy is made at the first changed sub-shape: most of the shapes passed here are not changed
  // and are returned as they are.
  TopoDS_Shape       aResult;
  TopAbs_Orientation anOrient     = theShape.Orientation();
  int                aLocStatus   = myStatus;
  int                aNbUnchanged = 0;

  // Apply recorded modifications to subshapes
  for (TopoDS_Iterator anIt(theShape, false); anIt.More(); anIt.Next())
  {
    const TopoDS_Shape& aSh = anIt.Value();
    aNewShape               = applyImpl(aSh, theUntil, &anInFlight);
    if (aNewShape == aSh)
    {
      if (aResult.IsNull())
      {
        ++aNbUnchanged;
        aSh.TShape()->Free(false); // as the builder does
        continue;
      }
    }
    else
    {
      if (aResult.IsNull())
      {
        aResult = theShape.EmptyCopied();
        aResult.Orientation(TopAbs_FORWARD); // protect against INTERNAL or EXTERNAL shapes
        BRep_Builder    aBuilder;
        TopoDS_Iterator aBefore(theShape, false);
        for (int i = 0; i < aNbUnchanged; ++i, aBefore.Next())
        {
          aBuilder.Add(aResult, aBefore.Value());
        }
        if (aNbUnchanged > 0)
        {
          aLocStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE3);
        }
      }
      if (ShapeExtend::DecodeStatus(myStatus, ShapeExtend_DONE4))
      {
        aLocStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE4);
      }
    }
    if (aNewShape.IsNull())
    {
      aLocStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE4);
      continue;
    }
    aLocStatus |= ShapeExtend::EncodeStatus(ShapeExtend_DONE3);
    aLocStatus |= addReplacement(aResult, aNewShape, aSh.ShapeType());
  }
  if (aResult.IsNull())
  {
    return theShape;
  }

  // Restore range on edge broken by EmptyCopied()
  if (aST == TopAbs_EDGE)
  {
    ShapeBuild_Edge anSBE;
    anSBE.CopyRanges(TopoDS::Edge(aResult), TopoDS::Edge(theShape));
  }
  else if (aST == TopAbs_WIRE || aST == TopAbs_SHELL)
  {
    aResult.Closed(BRep_Tool::IsClosed(aResult));
  }
  aResult.Orientation(anOrient);
  myStatus = aLocStatus;

  replace(theShape, aResult, aResult.IsNull() ? TReplacementKind_Remove : TReplacementKind_Modify);

  return aResult;
}

//=================================================================================================

int ShapeBuild_ReShape::Status(const TopoDS_Shape& theShape,
                               TopoDS_Shape&       theNewShape,
                               const bool          theLast)
{
  return BRepTools_ReShape::Status(theShape, theNewShape, theLast);
}

//=================================================================================================

bool ShapeBuild_ReShape::Status(const ShapeExtend_Status theStatus) const
{
  return ShapeExtend::DecodeStatus(myStatus, theStatus);
}
