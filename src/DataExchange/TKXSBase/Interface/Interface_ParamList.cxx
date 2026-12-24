// Created on: 2008-01-21
// Created by: Galina KULIKOVA
// Copyright (c) 2008-2014 OPEN CASCADE SAS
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

#include <Interface_FileParameter.hxx>
#include <Interface_ParamList.hxx>
#include <OSD_Parallel.hxx>
#include <Standard_Type.hxx>

IMPLEMENT_STANDARD_RTTIEXT(Interface_ParamList, Standard_Transient)

//=================================================================================================

Interface_ParamList::Interface_ParamList(const int theIncrement)
    : myBlockShift(0)
{
  while ((1 << myBlockShift) < theIncrement && myBlockShift < 30)
  {
    ++myBlockShift;
  }
}

//=================================================================================================

void Interface_ParamList::Extend(const int theLength)
{
  if (theLength <= myLength)
  {
    return;
  }
  const int aFirst = static_cast<int>(myBlocks.size());
  const int aLast  = ((theLength - 1) >> myBlockShift) + 1;
  if (aLast > aFirst)
  {
    myBlocks.resize(aLast);
    OSD_Parallel::For(
      aFirst,
      aLast,
      [this](const int theBlock) {
        myBlocks[theBlock].reset(
          new Interface_FileParameter[static_cast<size_t>(1) << myBlockShift]);
      },
      aLast - aFirst < 2);
  }
  myLength = theLength;
}

//=================================================================================================

void Interface_ParamList::SetValue(const int theIndex, const Interface_FileParameter& theValue)
{
  ChangeValue(theIndex) = theValue;
}

//=================================================================================================

const Interface_FileParameter& Interface_ParamList::Value(const int theIndex) const
{
  const int anIndex = theIndex - 1;
  return myBlocks[anIndex >> myBlockShift][anIndex & ((1 << myBlockShift) - 1)];
}

//=================================================================================================

Interface_FileParameter& Interface_ParamList::ChangeValue(const int theIndex)
{
  if (theIndex > myLength)
  {
    Extend(theIndex);
  }
  const int anIndex = theIndex - 1;
  return myBlocks[anIndex >> myBlockShift][anIndex & ((1 << myBlockShift) - 1)];
}

void Interface_ParamList::Clear()
{
  myBlocks.clear();
  myLength = 0;
}
