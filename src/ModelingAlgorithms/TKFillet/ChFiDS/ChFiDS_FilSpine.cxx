// Created on: 1995-04-24
// Created by: Modelistation
// Copyright (c) 1995-1999 Matra Datavision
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

#include <ChFiDS_FilSpine.hxx>
#include <ChFiDS_ElSpine.hxx>
#include <NCollection_List.hxx>
#include <ElCLib.hxx>
#include <algorithm>
#include <GeomAbs_CurveType.hxx>
#include <gp_Vec.hxx>
#include <gp_XY.hxx>
#include <Law_Composite.hxx>
#include <Law_Constant.hxx>
#include <Law_Function.hxx>
#include <Law_Interpol.hxx>
#include <Law_S.hxx>
#include <Law_Linear.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_Type.hxx>
#include <gp_Pnt2d.hxx>
#include <NCollection_Array1.hxx>
#include <Standard_Integer.hxx>
#include <NCollection_HArray1.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>

IMPLEMENT_STANDARD_RTTIEXT(ChFiDS_FilSpine, ChFiDS_Spine)

//=================================================================================================

ChFiDS_FilSpine::ChFiDS_FilSpine() = default;

ChFiDS_FilSpine::ChFiDS_FilSpine(const double Tol)
    : ChFiDS_Spine(Tol)
{
}

//=================================================================================================

void ChFiDS_FilSpine::Reset(const bool AllData)
{
  ChFiDS_Spine::Reset(AllData);
  laws.Clear();
  if (AllData)
  {
    parandrad.Clear();
    section    = BlendFunc_SectionFamily();
    secondLeg  = 0.0;
    transition = ChFiDS_RadiusTransition::Smooth;
  }
  else // Complete parandrad
  {
    double spinedeb = FirstParameter();
    double spinefin = LastParameter();

    gp_XY FirstUandR = parandrad.First();
    gp_XY LastUandR  = parandrad.Last();
    if (std::abs(spinedeb - FirstUandR.X()) > gp::Resolution())
    {
      FirstUandR.SetX(spinedeb);
      parandrad.Prepend(FirstUandR);
    }
    if (std::abs(spinefin - LastUandR.X()) > gp::Resolution())
    {
      LastUandR.SetX(spinefin);
      parandrad.Append(LastUandR);
    }

    if (IsPeriodic())
    {
      parandrad(parandrad.Length()).SetY(parandrad(1).Y());
    }
  }
}

//=================================================================================================

void ChFiDS_FilSpine::SetRadius(const double Radius, const TopoDS_Edge& E)
{
  splitdone = false;
  int   IE  = Index(E);
  gp_XY FirstUandR(0., Radius), LastUandR(1., Radius);
  SetRadius(FirstUandR, IE);
  SetRadius(LastUandR, IE);
}

//=================================================================================================

void ChFiDS_FilSpine::UnSetRadius(const TopoDS_Edge& E)
{
  splitdone = false;
  int IE    = Index(E);

  double Uf     = FirstParameter(IE);
  double Ul     = LastParameter(IE);
  int    ifirst = 0, ilast = 0;
  for (int i = 1; i <= parandrad.Length(); i++)
  {
    if (std::abs(parandrad(i).X() - Uf) <= gp::Resolution())
    {
      ifirst = i;
    }
    if (std::abs(parandrad(i).X() - Ul) <= gp::Resolution())
    {
      ilast = i;
    }
  }
  if (ifirst != 0 && ilast != 0)
  {
    parandrad.Remove(ifirst, ilast);
  }
}

//=================================================================================================

void ChFiDS_FilSpine::SetRadius(const double Radius, const TopoDS_Vertex& V)
{
  // a fillet of two legs has one size along its contour: no radius of a vertex, a point or a law
  if (secondLeg > 0.0)
  {
    throw Standard_DomainError(
      "ChFiDS_FilSpine::SetRadius: a fillet of two legs takes no law of its radius");
  }
  double npar = Absc(V);
  gp_XY  UandR(npar, Radius);
  SetRadius(UandR, 0);
}

//=================================================================================================

void ChFiDS_FilSpine::SetRadius(const double Radius)
{
  parandrad.Clear();
  gp_XY FirstUandR(FirstParameter(), Radius);
  gp_XY LastUandR(LastParameter(), Radius);
  SetRadius(FirstUandR, 0);
  SetRadius(LastUandR, 0);
}

//=================================================================================================

void ChFiDS_FilSpine::SetRadius(const gp_XY& UandR, const int IinC)
{
  // a fillet of two legs has one size along its contour: no radius of a vertex, a point or a law
  if (secondLeg > 0.0)
  {
    throw Standard_DomainError(
      "ChFiDS_FilSpine::SetRadius: a fillet of two legs takes no law of its radius");
  }
  double W;
  if (IinC == 0)
  {
    W = UandR.X();
  }
  else
  {
    double Uf = FirstParameter(IinC);
    double Ul = LastParameter(IinC);
    W         = Uf + UandR.X() * (Ul - Uf);
  }

  gp_XY pr(W, UandR.Y());
  int   i;
  for (i = 1; i <= parandrad.Length(); i++)
  {
    if (parandrad.Value(i).X() == W)
    {
      parandrad.ChangeValue(i).SetY(UandR.Y());
      if (!splitdone)
      {
        return;
      }
      else
      {
        break;
      }
    }
    else if (parandrad.Value(i).X() > W)
    {
      parandrad.InsertBefore(i, pr);
      if (!splitdone)
      {
        return;
      }
      else
      {
        break;
      }
    }
  }
  if (i == parandrad.Length() + 1)
  {
    parandrad.Append(pr);
  }

  // si le split est done il faut rejouer la law
  // correspondant au parametre W
  if (splitdone)
  {
    NCollection_List<occ::handle<ChFiDS_ElSpine>>::Iterator It(elspines);
    NCollection_List<occ::handle<Law_Function>>::Iterator   Itl(laws);
    occ::handle<ChFiDS_ElSpine>                             Els = It.Value();
    if (Els->IsPeriodic())
    {
      Itl.ChangeValue() = ComputeLaw(Els);
    }
    else
    {
      for (; It.More(); It.Next(), Itl.Next())
      {
        Els       = It.Value();
        double uf = Els->FirstParameter();
        double ul = Els->LastParameter();
        if (uf <= W && W <= ul)
        {
          Itl.ChangeValue() = ComputeLaw(Els);
        }
      }
    }
  }
}

//=================================================================================================

void ChFiDS_FilSpine::UnSetRadius(const TopoDS_Vertex& V)
{
  double npar = Absc(V);
  for (int i = 1; i <= parandrad.Length(); i++)
  {
    if (parandrad.Value(i).X() == npar)
    {
      parandrad.Remove(i);
      break;
    }
  }
}

//=================================================================================================

void ChFiDS_FilSpine::SetRadius(const occ::handle<Law_Function>& C, const int /*IinC*/)
{
  // a fillet of two legs has one size along its contour: no radius of a vertex, a point or a law
  if (secondLeg > 0.0)
  {
    throw Standard_DomainError(
      "ChFiDS_FilSpine::SetRadius: a fillet of two legs takes no law of its radius");
  }
  splitdone                                          = false;
  occ::handle<Law_Composite>                   prout = new Law_Composite();
  NCollection_List<occ::handle<Law_Function>>& lst   = prout->ChangeLaws();
  lst.Append(C);
  parandrad.Clear();
}

//=================================================================================================

bool ChFiDS_FilSpine::IsConstant() const
{
  if (parandrad.IsEmpty())
  {
    return false;
  }

  bool   isconst = true;
  double Radius  = parandrad(1).Y();
  for (int i = 2; i <= parandrad.Length(); i++)
  {
    if (std::abs(Radius - parandrad(i).Y()) > Precision::Confusion())
    {
      isconst = false;
      break;
    }
  }
  return isconst;
}

//=================================================================================================

bool ChFiDS_FilSpine::IsConstant(const int IE) const
{
  double Uf = FirstParameter(IE);
  double Ul = LastParameter(IE);

  double StartRad = 0.0, par, rad;
  int    i;
  for (i = 1; i < parandrad.Length(); i++)
  {
    par            = parandrad(i).X();
    rad            = parandrad(i).Y();
    double nextpar = parandrad(i + 1).X();
    if (std::abs(Uf - par) <= gp::Resolution()
        || (par < Uf && Uf < nextpar && nextpar - Uf > gp::Resolution()))
    {
      StartRad = rad;
      break;
    }
  }
  for (i++; i <= parandrad.Length(); i++)
  {
    par = parandrad(i).X();
    rad = parandrad(i).Y();
    if (std::abs(rad - StartRad) > Precision::Confusion())
    {
      return false;
    }
    if (std::abs(Ul - par) <= gp::Resolution())
    {
      return true;
    }
    if (par > Ul)
    {
      return true;
    }
  }
  return true;
}

//=================================================================================================

double ChFiDS_FilSpine::Radius(const TopoDS_Edge& E) const
{
  int IE = Index(E);
  return Radius(IE);
}

//=================================================================================================

double ChFiDS_FilSpine::Radius(const int IE) const
{
  double Uf = FirstParameter(IE);
  double Ul = LastParameter(IE);

  double StartRad = 0., par, rad;
  int    i;
  for (i = 1; i < parandrad.Length(); i++)
  {
    par            = parandrad(i).X();
    rad            = parandrad(i).Y();
    double nextpar = parandrad(i + 1).X();
    if (std::abs(Uf - par) <= gp::Resolution()
        || (par < Uf && Uf < nextpar && nextpar - Uf > gp::Resolution()))
    {
      StartRad = rad;
      break;
    }
  }
  for (i++; i <= parandrad.Length(); i++)
  {
    par = parandrad(i).X();
    rad = parandrad(i).Y();
    if (std::abs(rad - StartRad) > Precision::Confusion())
    {
      throw Standard_DomainError("Edge is not constant");
    }
    if (std::abs(Ul - par) <= gp::Resolution())
    {
      return StartRad;
    }
    if (par > Ul)
    {
      return StartRad;
    }
  }
  return StartRad;
}

//=================================================================================================

double ChFiDS_FilSpine::Radius() const
{
  if (!IsConstant())
  {
    throw Standard_DomainError("Spine is not constant");
  }
  return parandrad(1).Y();
}

//=================================================================================================

void ChFiDS_FilSpine::AppendElSpine(const occ::handle<ChFiDS_ElSpine>& Els)
{
  ChFiDS_Spine::AppendElSpine(Els);
  AppendLaw(Els);
}

//=================================================================================================

void ChFiDS_FilSpine::AppendLaw(const occ::handle<ChFiDS_ElSpine>& Els)
{
  occ::handle<Law_Composite> l = ComputeLaw(Els);
  laws.Append(l);
}

//=================================================================================================

void ChFiDS_FilSpine::UpdateLaws()
{
  NCollection_List<occ::handle<ChFiDS_ElSpine>>::Iterator It(elspines);
  NCollection_List<occ::handle<Law_Function>>::Iterator   Itl(laws);
  for (; It.More() && Itl.More(); It.Next(), Itl.Next())
  {
    Itl.ChangeValue() = ComputeLaw(It.Value());
  }
}

//=================================================================================================

// A radius is laid at an abscissa W of the spine, but the walker reads the law at the parameter
// of the ElSpine. ChFi3d_PerformElSpine joins the edges into one BSpline and spreads its knots
// linearly over the abscissa range, so that parameter is not the arc length: on an obround of
// R10 arcs and 30 mm straights cut at 30 deg the point ElSpine(W) stands up to 1.40 mm along the
// edge from Spine(W), a law of 33 nodes an edge (1.06 mm apart) lands on the neighbour node and
// a rounding by a chord corrected pass after pass drifts to -9.6 .. +7.8 % in 5 passes. W is
// turned into the parameter of the ElSpine's point nearest Spine(W) by Newton steps on
// (C(u) - P).C'(u) started at u = W, which keeps the order of the nodes and the period; the same
// chord then holds -0.23 .. +0.20 % from the third pass. Before the ElSpine has its curve, or for
// W outside a bounded ElSpine, W is kept.
static double ElSpineParameter(ChFiDS_Spine& theSpine, const ChFiDS_ElSpine& theEls, const double theW)
{
  // The foot is at most a few mm from the start; 20 steps bound a stall. A Newton of its own, not
  // Extrema_LocateExtPC: on the elspine that search found no minimum where this does, the law was read
  // at the abscissa again, and a rounding by a chord of a cut cylinder and along a tangent chain lost
  // its width. On a closed elspine the foot is left as the search reaches it, not taken back into the
  // period: the law is read along the elspine unwrapped (wrapped, a rounding by a chord along a closed
  // tangent chain lost its width).
  constexpr int aMaxSteps = 20;
  if (theEls.GetType() == GeomAbs_OtherCurve)
  {
    return theW;
  }
  const double aFirst     = theEls.FirstParameter();
  const double aLast      = theEls.LastParameter();
  const bool   isPeriodic = theEls.IsPeriodic();
  if (!isPeriodic && (theW < aFirst - Precision::PConfusion() || theW > aLast + Precision::PConfusion()))
  {
    return theW;
  }
  const gp_Pnt aTarget = theSpine.Value(theW);
  double       aU      = isPeriodic ? theW : std::clamp(theW, aFirst, aLast);
  for (int aStep = 0; aStep < aMaxSteps; ++aStep)
  {
    gp_Pnt aP;
    gp_Vec aD1, aD2;
    theEls.D2(aU, aP, aD1, aD2);
    const gp_Vec aGap(aTarget, aP);
    const double aSlope = aD1.SquareMagnitude() + aGap.Dot(aD2);
    if (aSlope <= gp::Resolution())
    {
      break;
    }
    const double aPrev = aU;
    aU -= aGap.Dot(aD1) / aSlope;
    if (!isPeriodic)
    {
      aU = std::clamp(aU, aFirst, aLast);
    }
    if (std::abs(aU - aPrev) < Precision::PConfusion())
    {
      break;
    }
  }
  // A step that lands farther than the start is no foot of the point: the abscissa stays.
  if (theEls.Value(aU).SquareDistance(aTarget) > theEls.Value(theW).SquareDistance(aTarget))
  {
    return theW;
  }
  return aU;
}

static void mklaw(NCollection_List<occ::handle<Law_Function>>& res,
                  ChFiDS_Spine&                                spine,
                  const ChFiDS_ElSpine&                        els,
                  const NCollection_Sequence<gp_XY>&           pr,
                  const double                                 curdeb,
                  const double                                 curfin,
                  const double                                 Rdeb,
                  const double                                 Rfin,
                  const bool                                   recadre,
                  const double                                 deb,
                  const double                                 fin,
                  const double                                 tol3d,
                  const ChFiDS_RadiusTransition                transition)
{
  // straight between each two radii: a line of the radius between every two points, its slope
  // breaking at each point (an edge of 40, radii 2, 4, 2 at 0, 20, 40: 3.975 at 20.25, the volume
  // taken 80.118019 exactly, where the smooth curve through 41 points gave 3.99032 and 80.145780)
  const bool                  isStraight = transition == ChFiDS_RadiusTransition::Straight;
  NCollection_Sequence<gp_XY> npr;
  double                      rad = Rdeb, raf = Rfin;
  bool                        yaunpointsurledeb = false;
  bool                        yaunpointsurlefin = false;
  if (!pr.IsEmpty())
  {
    for (int i = 1; i <= pr.Length(); i++)
    {
      const gp_XY& cur  = pr.Value(i);
      double       wcur = cur.X();
      if (recadre)
      {
        wcur = ElCLib::InPeriod(wcur, deb, fin);
      }
      wcur = ElSpineParameter(spine, els, wcur);
      if (curdeb - tol3d <= wcur && wcur <= curfin + tol3d)
      {
        if (wcur - curdeb < tol3d)
        {
          yaunpointsurledeb = true;
          gp_XY ncur        = cur;
          if (Rdeb < 0.)
          {
            rad = cur.Y();
          }
          ncur.SetCoord(curdeb, rad);
          npr.Append(ncur);
        }
        else if (curfin - wcur < tol3d)
        {
          yaunpointsurlefin = true;
          gp_XY ncur        = cur;
          if (Rfin < 0.)
          {
            raf = cur.Y();
          }
          ncur.SetCoord(curfin, raf);
          npr.Append(ncur);
        }
        else
        {
          npr.Append(gp_XY(wcur, cur.Y()));
        }
      }
    }
  }

  if (npr.IsEmpty())
  {
    if (Rdeb < 0. && Rfin < 0.)
    {
      throw Standard_DomainError("Impossible to create the law");
    }
    else if (Rdeb < 0. || Rfin < 0.)
    {
      double                    r   = (Rfin < 0.) ? Rdeb : Rfin;
      occ::handle<Law_Constant> loi = new Law_Constant();
      loi->Set(r, curdeb, curfin);
      res.Append(loi);
    }
    else
    {
      if (isStraight)
      {
        occ::handle<Law_Linear> loi = new Law_Linear();
        loi->Set(curdeb, Rdeb, curfin, Rfin);
        res.Append(loi);
      }
      else
      {
        occ::handle<Law_S> loi = new Law_S();
        loi->Set(curdeb, Rdeb, curfin, Rfin);
        res.Append(loi);
      }
    }
  }
  else
  {
    if (!yaunpointsurledeb && Rdeb >= 0.)
    {
      npr.Append(gp_XY(curdeb, Rdeb));
    }
    if (!yaunpointsurlefin && Rfin >= 0.)
    {
      npr.Append(gp_XY(curfin, Rfin));
    }
    int nbp = npr.Length();
    //    for(int i = 1; i < nbp; i++){
    int i;
    for (i = 1; i < nbp; i++)
    {
      for (int j = i + 1; j <= nbp; j++)
      {
        if (npr.Value(i).X() > npr.Value(j).X())
        {
          gp_XY temp         = npr.Value(i);
          npr.ChangeValue(i) = npr.Value(j);
          npr.ChangeValue(j) = temp;
        }
      }
    }
    // Duplicates are removed.
    bool fini = (nbp <= 1);
    i         = 1;
    while (!fini)
    {
      if (fabs(npr.Value(i).X() - npr.Value(i + 1).X()) < tol3d)
      {
        npr.Remove(i);
        nbp--;
      }
      else
      {
        i++;
      }
      fini = (i >= nbp);
    }

    if (rad < 0.)
    {
      occ::handle<Law_Constant> loi = new Law_Constant();
      loi->Set(npr.First().Y(), curdeb, npr.First().X());
      res.Append(loi);
    }
    if (nbp > 1 && isStraight)
    {
      for (int l = 1; l < nbp; l++)
      {
        occ::handle<Law_Linear> piece = new Law_Linear();
        piece->Set(npr.Value(l).X(), npr.Value(l).Y(), npr.Value(l + 1).X(), npr.Value(l + 1).Y());
        res.Append(piece);
      }
    }
    else if (nbp > 1)
    {
      NCollection_Array1<gp_Pnt2d> tpr(1, nbp);
      for (int l = 1; l <= nbp; l++)
      {
        tpr(l).SetXY(npr.Value(l));
      }
      occ::handle<Law_Interpol> curloi = new Law_Interpol();
      curloi->Set(tpr, 0., 0., false);
      res.Append(curloi);
    }
    if (raf < 0.)
    {
      occ::handle<Law_Constant> loi = new Law_Constant();
      loi->Set(npr.Last().Y(), npr.Last().X(), curfin);
      res.Append(loi);
    }
  }
}

//=================================================================================================

occ::handle<Law_Composite> ChFiDS_FilSpine::ComputeLaw(const occ::handle<ChFiDS_ElSpine>& Els)
{
  double tol3d = Precision::Confusion();
  double deb, fin, curdeb, curfin;
  curdeb = deb = Els->FirstParameter();
  curfin = fin = Els->LastParameter();
  int ideb     = Index(deb, true);
  int ifin     = Index(fin, false);
  int len      = NbEdges();
  // if the spine is periodic, attention to the index and parameters
  double spinedeb = FirstParameter();
  double spinefin = LastParameter();

  int nbed   = ifin - ideb + 1;
  int bidfin = ifin;

  occ::handle<Law_Composite>                   loi  = new Law_Composite();
  NCollection_List<occ::handle<Law_Function>>& list = loi->ChangeLaws();
  double                                       Rdeb = 0., Rfin = 0., Rcur;
  int                                          icur = 1;
  occ::handle<Law_S>                           sl;
  occ::handle<Law_Constant>                    lastloi;
  bool                                         lawencours = false;

  if (IsPeriodic())
  {
    if (deb < 0 && ideb > ifin)
    {
      bidfin += len;
    }
    else if (fin > LastParameter(len) && ideb > ifin)
    {
      bidfin += len;
    }
    nbed = bidfin - ideb + 1;
  }
  NCollection_Array1<int> ind(1, nbed);
  int                     j = 1;
  for (int i = ideb; i <= bidfin; i++)
  {
    ind(j++) = ((i - 1) % len) + 1;
  }

  if (Els->IsPeriodic())
  {
    // A pereodic composite is created at range, which is eventually
    // offset relatively to the elspine, to avoid a single point at
    // origin.
    loi->SetPeriodic();
    // Is there a constant edge?
    //    for(int k = 1; k <= len; k++){
    int k;
    for (k = 1; k <= len; k++)
    {
      if (IsConstant(k))
      { // yes  !
        spinedeb = FirstParameter(k);
        spinefin = spinedeb + Period();
        deb = curdeb = ElSpineParameter(*this, *Els, spinedeb);
        fin          = deb + Period();
        for (int l = 1; l <= len; l++)
        {
          ind(l) = ((k + l - 2) % len) + 1;
        }
        Rdeb = Rfin = Radius(k);
        icur++;
        if (len == 1)
        {
          curfin = ElSpineParameter(*this, *Els, LastParameter(k)); // because InPeriod will make 0.!!!
        }
        else
        {
          curfin = ElSpineParameter(*this, *Els, ElCLib::InPeriod(LastParameter(k), spinedeb, spinefin));
        }
        occ::handle<Law_Constant> curloi = new Law_Constant();
        curloi->Set(Rdeb, curdeb, curfin);
        list.Append(curloi);
        curdeb = curfin;
        break;
      }
    }
    if (k > len)
    { // no !
      if (parandrad.IsEmpty())
      {
        throw Standard_DomainError("Radius not defined");
      }
      int nbp = parandrad.Length();
      if (nbp > 1)
      {
        deb = ElSpineParameter(*this, *Els, parandrad.First().X());
        fin = deb + Period();
        if (ElSpineParameter(*this, *Els, parandrad.Last().X()) - fin < -tol3d)
        {
          nbp++;
        }
      }
      else
      {
        nbp++;
      }
      NCollection_Array1<gp_Pnt2d> pr(1, nbp);
      for (int l = 1; l < nbp; l++)
      {
        pr(l).SetCoord(ElSpineParameter(*this, *Els, parandrad(l).X()), parandrad(l).Y());
      }
      pr(nbp).SetCoord(fin, pr(1).Y());
      if (transition == ChFiDS_RadiusTransition::Straight)
      {
        for (int l = 1; l < nbp; l++)
        {
          occ::handle<Law_Linear> piece = new Law_Linear();
          piece->Set(pr(l).X(), pr(l).Y(), pr(l + 1).X(), pr(l + 1).Y());
          list.Append(piece);
        }
        return loi;
      }
      occ::handle<Law_Interpol> curloi = new Law_Interpol();
      curloi->Set(pr, true);
      list.Append(curloi);
      return loi;
    }
  }
  else if (IsPeriodic())
  {
    // start radius.
    if (IsConstant(ind(1)))
    {
      Rdeb   = Radius(ind(1));
      curfin = LastParameter(ind(1));
      curfin = ElCLib::InPeriod(curfin, spinedeb + tol3d, spinefin + tol3d);
      curfin = std::min(fin, ElSpineParameter(*this, *Els, curfin));
      occ::handle<Law_Constant> curloi = new Law_Constant();
      curloi->Set(Rdeb, curdeb, curfin);
      list.Append(curloi);
      curdeb = curfin;
      icur++;
    }
    else
    {
      // There is inevitably kpart right before!
      int iprec = (ind(1) - 1);
      if (iprec == 0)
      {
        iprec = len;
      }
      if (IsConstant(iprec))
      {
        Rdeb = Radius(iprec);
      }
      else
      {
        throw Standard_DomainError("AppendLaw : previous constant is missing!");
      }
      lawencours = true;
    }
    // the raduis at end.
    if (IsConstant(ind(nbed)))
    {
      Rfin = Radius(ind(nbed));
    }
    else
    {
      // There is inevitably kpart right after!
      int isuiv = (ind(nbed) + 1);
      if (isuiv == len + 1)
      {
        isuiv = 1;
      }
      if (IsConstant(isuiv))
      {
        Rfin = Radius(isuiv);
      }
      else
      {
        throw Standard_DomainError("AppendLaw : next constant is missing!");
      }
    }
  }
  else
  {
    // the radius at start.
    if (IsConstant(ind(1)))
    {
      Rdeb                             = Radius(ind(1));
      curfin = std::min(fin, ElSpineParameter(*this, *Els, LastParameter(ind(1))));
      occ::handle<Law_Constant> curloi = new Law_Constant();
      curloi->Set(Rdeb, curdeb, curfin);
      list.Append(curloi);
      curdeb = curfin;
      icur++;
    }
    else
    {
      if (ind(1) > 1)
      {
        if (IsConstant(ind(1) - 1))
        {
          Rdeb = Radius(ind(1) - 1);
        }
        else
        {
          throw Standard_DomainError("AppendLaw : previous constant is missing");
        }
      }
      else if (parandrad.IsEmpty())
      {
        throw Standard_DomainError("AppendLaw : no radius on vertex");
      }
      else
      {
        Rdeb = -1.;
      }
      lawencours = true;
    }
    // the radius at end.
    if (IsConstant(ind(nbed)))
    {
      Rfin = Radius(ind(nbed));
    }
    else
    {
      if (ind(nbed) < len)
      {
        if (IsConstant(ind(nbed) + 1))
        {
          Rfin = Radius(ind(nbed) + 1);
        }
        else
        {
          throw Standard_DomainError("AppendLaw : next constant is missing");
        }
      }
      else if (parandrad.IsEmpty())
      {
        throw Standard_DomainError("AppendLaw : no radius on vertex");
      }
      else
      {
        Rfin = -1.;
      }
    }
  }

  // There are infos on the extremities of the elspine,
  // all edges are parsed
  for (; icur <= nbed; icur++)
  {
    if (IsConstant(ind(icur)))
    {
      Rcur = Radius(ind(icur));
      if (lawencours)
      {
        NCollection_List<occ::handle<Law_Function>> temp;
        mklaw(temp,
              *this,
              *Els,
              parandrad,
              curdeb,
              curfin,
              Rdeb,
              Rcur,
              IsPeriodic(),
              spinedeb,
              spinefin,
              tol3d,
              transition);
        list.Append(temp);
        lawencours = false;
        curdeb     = curfin;
      }
      curfin = LastParameter(ind(icur));
      if (IsPeriodic())
      {
        curfin = ElCLib::InPeriod(curfin, spinedeb + tol3d, spinefin + tol3d);
        if (ind(icur) == ind(nbed))
        {
          // Attention the curfin can be wrong if the last edge passes
          // above the  origin periodic spline.
          double biddeb = FirstParameter(ind(icur));
          biddeb        = ElCLib::InPeriod(biddeb, spinedeb + tol3d, spinefin + tol3d);
          if (biddeb >= curfin)
          {
            curfin = fin;
          }
          else
          {
            curfin = std::min(fin, ElSpineParameter(*this, *Els, curfin));
          }
        }
        else
        {
          curfin = std::min(fin, ElSpineParameter(*this, *Els, curfin));
        }
      }
      else
      {
        curfin = ElSpineParameter(*this, *Els, curfin);
      }
      if ((curfin - curdeb) > tol3d)
      {
        Rdeb                             = Rcur;
        occ::handle<Law_Constant> curloi = new Law_Constant();
        curloi->Set(Rdeb, curdeb, curfin);
        list.Append(curloi);
        curdeb = curfin;
      }
    }
    else
    {
      curfin = LastParameter(ind(icur));
      if (IsPeriodic())
      {
        curfin = ElCLib::InPeriod(curfin, spinedeb + tol3d, spinefin + tol3d);
      }
      curfin     = std::min(fin, ElSpineParameter(*this, *Els, curfin));
      lawencours = true;
      if (ind(icur) == ind(nbed))
      {
        // Attention the curfin can be wrong if the last edge passes
        // above the  origin periodic spline.
        if (IsPeriodic())
        {
          double biddeb = FirstParameter(ind(icur));
          curfin        = LastParameter(ind(icur));
          biddeb        = ElCLib::InPeriod(biddeb, spinedeb + tol3d, spinefin + tol3d);
          curfin        = ElCLib::InPeriod(curfin, spinedeb + tol3d, spinefin + tol3d);
          if (biddeb >= curfin)
          {
            curfin = fin;
          }
          else
          {
            curfin = std::min(fin, ElSpineParameter(*this, *Els, curfin));
          }
        }
        // or if it is the end of spine with extension.
        else if (ind(icur) == len)
        {
          curfin = fin;
        }
        NCollection_List<occ::handle<Law_Function>> temp;
        mklaw(temp,
              *this,
              *Els,
              parandrad,
              curdeb,
              curfin,
              Rdeb,
              Rfin,
              IsPeriodic(),
              spinedeb,
              spinefin,
              tol3d,
              transition);
        list.Append(temp);
      }
    }
  }
  if (!lastloi.IsNull())
  {
    list.Append(lastloi);
  }
  return loi;
}

//=================================================================================================

occ::handle<Law_Composite> ChFiDS_FilSpine::Law(const occ::handle<ChFiDS_ElSpine>& Els) const
{
  NCollection_List<occ::handle<ChFiDS_ElSpine>>::Iterator Itsp(elspines);
  NCollection_List<occ::handle<Law_Function>>::Iterator   Itl(laws);
  for (; Itsp.More(); Itsp.Next(), Itl.Next())
  {
    if (Els == Itsp.Value())
    {
      return occ::down_cast<Law_Composite>(Itl.Value());
    }
  }
  return occ::handle<Law_Composite>();
}

//=================================================================================================

occ::handle<Law_Function>& ChFiDS_FilSpine::ChangeLaw(const TopoDS_Edge& E)
{
  if (!SplitDone())
  {
    throw Standard_DomainError("ChFiDS_FilSpine::ChangeLaw : the limits are not up-to-date");
  }
  int IE = Index(E);
  if (IsConstant(IE))
  {
    throw Standard_DomainError("ChFiDS_FilSpine::ChangeLaw : no law on constant edges");
  }
  occ::handle<ChFiDS_ElSpine> hsp = ElSpine(IE);
  double                      w   = 0.5 * (FirstParameter(IE) + LastParameter(IE));
  occ::handle<Law_Composite>  lc  = Law(hsp);
  return lc->ChangeElementaryLaw(w);
}

//=================================================================================================

double ChFiDS_FilSpine::MaxRadFromSeqAndLaws() const
{
  double MaxRad = 0.;

  for (int i = 1; i <= parandrad.Length(); i++)
  {
    if (parandrad(i).Y() > MaxRad)
    {
      MaxRad = parandrad(i).Y();
    }
  }

  NCollection_List<occ::handle<Law_Function>>::Iterator itl(laws);
  for (; itl.More(); itl.Next())
  {
    occ::handle<Law_Function> law = itl.Value();
    double                    fpar, lpar, par, delta, rad;
    law->Bounds(fpar, lpar);
    delta = (lpar - fpar) * 0.2;
    for (int i = 0; i <= 4; i++)
    {
      par = fpar + i * delta;
      rad = law->Value(par);
      if (rad > MaxRad)
      {
        MaxRad = rad;
      }
    }
    rad = law->Value(lpar);
    if (rad > MaxRad)
    {
      MaxRad = rad;
    }
  }

  return MaxRad;
}

//=================================================================================================

void ChFiDS_FilSpine::SetSection(const BlendFunc_SectionFamily& Family)
{
  // a conic's shoulder lies strictly between the chord and the meeting of the tangents: at 1 its weight divides by
  // nought, at 0 or below the weight is no weight; a curvature-continuous leg lies strictly inside half the tangent
  if (Family.Kind == BlendFunc_ConicSection && !(Family.Rho > 0.0 && Family.Rho < 1.0))
  {
    throw Standard_DomainError("ChFiDS_FilSpine::SetSection: the shoulder of a conic out of (0, 1)");
  }
  if (Family.Kind == BlendFunc_CurvatureContinuousSection && !(Family.Leg > 0.0 && Family.Leg < 0.5))
  {
    throw Standard_DomainError("ChFiDS_FilSpine::SetSection: the leg of a curvature-continuous section out of (0, 0.5)");
  }
  if (secondLeg > 0.0 && Family.Kind == BlendFunc_CurvatureContinuousSection)
  {
    throw Standard_DomainError(
      "ChFiDS_FilSpine::SetSection: a fillet of two legs has no curvature-continuous section");
  }
  section         = Family;
  section.TwoLegs = secondLeg > 0.0;
}

//=================================================================================================

const BlendFunc_SectionFamily& ChFiDS_FilSpine::Section() const
{
  return section;
}

//=================================================================================================

void ChFiDS_FilSpine::SetSecondLeg(const double Second)
{
  if (Second < 0.0)
  {
    throw Standard_DomainError("ChFiDS_FilSpine::SetSecondLeg: a leg below nought");
  }
  if (Second > 0.0 && (section.Kind == BlendFunc_CurvatureContinuousSection || !IsConstant()))
  {
    throw Standard_DomainError(
      "ChFiDS_FilSpine::SetSecondLeg: two legs for a constant arc or conic section only");
  }
  secondLeg       = Second;
  section.TwoLegs = Second > 0.0;
}

//=================================================================================================

double ChFiDS_FilSpine::SecondLeg() const
{
  return secondLeg;
}

//=================================================================================================

void ChFiDS_FilSpine::SetTransition(const ChFiDS_RadiusTransition theTransition)
{
  transition = theTransition;
}

//=================================================================================================

ChFiDS_RadiusTransition ChFiDS_FilSpine::Transition() const
{
  return transition;
}
