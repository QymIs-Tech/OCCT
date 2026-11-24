// Created on: 1993-11-17
// Created by: Isabelle GRIGNON
// Copyright (c) 1993-1999 Matra Datavision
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

#ifndef _ChFiDS_ErrorStatus_HeaderFile
#define _ChFiDS_ErrorStatus_HeaderFile

//! --- Purpose status concerning the cause of the error
enum ChFiDS_ErrorStatus
{
  ChFiDS_Ok,
  ChFiDS_Error,
  ChFiDS_WalkingFailure,
  ChFiDS_StartsolFailure,
  ChFiDS_TwistedSurface,
  //! The stripe was built, and it crosses the stripe of a neighbouring contour: both of the pair carry this status.
  ChFiDS_StripesCross,
  //! The stripes were built and merged, and the blends meeting across a face they ate whole left no
  //! sound body (a plane face turned inside out, a loop of no length, a hole in the shell): every
  //! contour carries this status.
  ChFiDS_FaceEaten
};

#endif // _ChFiDS_ErrorStatus_HeaderFile
