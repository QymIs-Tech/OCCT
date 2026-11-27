// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BRepFilletAPI_LipKeptOnItsEdge_HeaderFile
#define _BRepFilletAPI_LipKeptOnItsEdge_HeaderFile

#include <BRepFilletAPI_LaidShape.hxx>
#include <TopoDS_Edge.hxx>

//! A ROUNDING KEPT ON ITS EDGE PAST THE STEP OF A LIP, laid directly: a straight convex edge
//! between two perpendicular planes, the front F and the top T, rounded R; T is R wide or wider
//! over the deep part of the spine and narrows at a step (a plane across the spine) to a lip w wide
//! (0 < w < R) to the end of the spine. Past the step the ball does not run off the lip over its
//! back: it turns about the point where its contact met the step (a horn torus R, R), its path
//! kinks where it reaches the lip's edge (a sphere) and it rolls on along that edge touching the
//! front (a cylinder on the edge). The body less what lies between its edge and the union of the
//! balls on that path: four pieces - the prism of the deep part, the turn (a wedge less the torus),
//! the kink (a prism less the sphere), the prism along the lip - cut from the body at once and the
//! coplanar faces merged. Recognised exactly: the body inside the box the pieces reach is the
//! model of the lip (a step w wide and d deep) to 1e-9 of its volume; the back of the lip, cut by
//! the turn, does not reach the plate beyond it ((R - w)^2 + (R - d)^2 <= R^2 or d >= R). The plate
//! 20 long, R3, the lip from the middle w 1, 1.5, 2, 2.5 wide and 1 deep: 1833.057854,
//! 1833.937223, 1835.218709, 1837.468463 mm^3, against the union of the balls integrated over
//! columns 1833.0579, 1833.9373, 1835.2188, 1837.4686.
class BRepFilletAPI_LipKeptOnItsEdge
{
public:
  //! theBody with theSpine rounded theRadius laid into theLaid; false, theLaid untouched, where the
  //! edge and its faces are no lip as above or the pieces do not leave one sound solid.
  Standard_EXPORT static bool Lay(const TopoDS_Shape&      theBody,
                                  const TopoDS_Edge&       theSpine,
                                  const double             theRadius,
                                  BRepFilletAPI_LaidShape& theLaid);
};

#endif
