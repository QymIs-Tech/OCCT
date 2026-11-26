// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef ChFi3d_WorkDone_HeaderFile
#define ChFi3d_WorkDone_HeaderFile

//! THE WORK A BLEND DID, counted since its builder was made or reset, over its edges added
//! and its builds: what grows with the pairs
//! of its edges where it ought to grow as its edges (a plate of n x n pockets rounded every top
//! edge: pairs and curves 14-15 times from 4 x 4 to 8 x 8 where the edges grow 3.8 times).
struct ChFi3d_WorkDone
{
  //! The pairs of stripes looked at against each other: for meeting on a face, and for a ridge.
  int StripePairs = 0;
  //! The curves of faces hatched against the lines of contact of particular cases.
  int CurvesWalked = 0;
  //! The bounds and classifiers of faces made: a face read in an Add and read again by a build
  //! counts twice.
  int FacesRead = 0;
};

#endif
