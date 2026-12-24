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

#include <Interface_Check.hxx>
#include <Interface_CheckFailure.hxx>
#include <Interface_CheckIterator.hxx>
#include <Interface_CheckTool.hxx>
#include <Interface_EntityIterator.hxx>
#include <Interface_GeneralModule.hxx>
#include <Interface_GTool.hxx>
#include <Interface_HGraph.hxx>
#include <Interface_InterfaceModel.hxx>
#include <MoniTool_Macros.hxx>
#include <OSD_Parallel.hxx>
#include <Interface_Protocol.hxx>
#include <Interface_ReportEntity.hxx>
#include <Interface_ShareTool.hxx>
#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>
#include <Standard_Transient.hxx>
#include <TCollection_HAsciiString.hxx>

#ifdef _WIN32
  #include <OSD_Exception.hxx>
#else
  #include <OSD_Signal.hxx>
#endif
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <vector>

static int errh = 1;

namespace
{
//! How many entities are checked between two asks whether to stop.
constexpr int THE_PORTION = 4096;

//! A check that has something to say, with the number of its entity in the model.
struct EntityCheck
{
  int                          Number;
  occ::handle<Interface_Check> Check;
};
} // namespace

static void raisecheck(Standard_Failure& theException, occ::handle<Interface_Check>& ach)
{
  char mess[100];
  Sprintf(mess, "** Exception Raised during Check : %s **", theException.ExceptionType());
  ach->AddFail(mess);
#ifdef _WIN32
  if (dynamic_cast<OSD_Exception*>(&theException) != nullptr)
  {
#else
  if (dynamic_cast<OSD_Signal*>(&theException) != nullptr)
  {
#endif

    throw theException;
  }
}

//  thestat : avoids CheckSuccess redoing a previously done calculation :
//  bit value 1 : Verify done, value 4 : and there are errors
//  bit value 2 : Analysis done, value 8 : and there are errors

//=================================================================================================

Interface_CheckTool::Interface_CheckTool(const occ::handle<Interface_InterfaceModel>& model,
                                         const occ::handle<Interface_Protocol>&       protocol)
    : thegtool(new Interface_GTool(protocol, model->NbEntities())),
      theshare(model, protocol)
{
  thestat = 0;
}

//=================================================================================================

Interface_CheckTool::Interface_CheckTool(const occ::handle<Interface_InterfaceModel>& model)
    : thegtool(model->GTool()),
      theshare(model, model->GTool())
{
  thestat = 0;
  thegtool->Reservate(model->NbEntities());
}

//=================================================================================================

Interface_CheckTool::Interface_CheckTool(const Interface_Graph& graph)
    : thegtool(graph.Model()->GTool()),
      theshare(graph)
{
}

//=================================================================================================

Interface_CheckTool::Interface_CheckTool(const occ::handle<Interface_HGraph>& hgraph)
    : thegtool(hgraph->Graph().Model()->GTool()),
      theshare(hgraph)
{
}

//=================================================================================================

void Interface_CheckTool::FillCheck(const occ::handle<Standard_Transient>& ent,
                                    const Interface_ShareTool&             sh,
                                    occ::handle<Interface_Check>&          ach)
{
  occ::handle<Interface_GeneralModule> module;
  int                                  CN;
  if (thegtool->Select(ent, module, CN))
  {
    //    Without try/catch (done by caller, avoids try/catch in loop)
    if (!errh)
    {
      module->CheckCase(CN, ent, sh, ach);
      return;
    }
    //    With try/catch
    try
    {
      OCC_CATCH_SIGNALS
      module->CheckCase(CN, ent, sh, ach);
    }
    catch (Standard_Failure& anException)
    {
      raisecheck(anException, ach);
    }
  }
  else
  {
    DeclareAndCast(Interface_ReportEntity, rep, ent);
    if (rep.IsNull())
    {
      return;
    }
    ach = rep->Check();
  }
  if (theshare.Graph().HasShareErrors(ent))
  {
    ach->AddFail("** Shared Items unknown from the containing Model");
  }
}

//=================================================================================================

void Interface_CheckTool::Print(const occ::handle<Interface_Check>& ach, Standard_OStream& S) const
{
  int i, nb;
  nb = ach->NbFails();
  if (nb > 0)
  {
    S << " Fail Messages : " << nb << " :\n";
  }
  for (i = 1; i <= nb; i++)
  {
    S << ach->Fail(i)->String() << "\n";
  }
  nb = ach->NbWarnings();
  if (nb > 0)
  {
    S << " Warning Messages : " << nb << " :\n";
  }
  for (i = 1; i <= nb; i++)
  {
    S << ach->Warning(i)->String() << "\n";
  }
}

//=================================================================================================

void Interface_CheckTool::Print(const Interface_CheckIterator& list, Standard_OStream& S) const
{
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  list.Print(S, model, false);
}

//  ....                General Check on a Model                ....

// Check: An Entity of a Model, designated by its rank

//=================================================================================================

occ::handle<Interface_Check> Interface_CheckTool::Check(const int num)
{
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  occ::handle<Standard_Transient>       ent   = model->Value(num);
  occ::handle<Interface_Check> ach = new Interface_Check(ent); // not filtered by "Warning": as is
  errh                             = 1;
  FillCheck(ent, theshare, ach);
  return ach;
}

//  CheckSuccess: test passes-doesn't pass, on CheckList(Fail) of Entities

//=================================================================================================

void Interface_CheckTool::CheckSuccess(const bool reset)
{
  if (reset)
  {
    thestat = 0;
  }
  if (thestat > 3)
  {
    throw Interface_CheckFailure // already tested with error
      ("Interface Model : Global Check");
  }
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  if (model->GlobalCheck()->NbFails() > 0)
  {
    throw Interface_CheckFailure("Interface Model : Global Check");
  }
  occ::handle<Interface_Check> modchk = new Interface_Check;
  model->VerifyCheck(modchk);
  if (!model->Protocol().IsNull())
  {
    model->Protocol()->GlobalCheck(theshare.Graph(), modchk);
  }
  if (modchk->HasFailed())
  {
    throw Interface_CheckFailure("Interface Model : Verify Check");
  }
  if (thestat == 3)
  {
    return; // everything tested and it passes
  }

  errh   = 0; // No try/catch, because we precisely raise
  int nb = model->NbEntities();
  for (int i = 1; i <= nb; i++)
  {
    if (model->IsErrorEntity(i))
    {
      throw Interface_CheckFailure("Interface Model : an Entity is recorded as Erroneous");
    }
    occ::handle<Standard_Transient> ent = model->Value(i);
    if (thestat & 1)
    {
      if (!model->IsErrorEntity(i))
      {
        continue; // already verify, remains analyse
      }
    }
    if (thestat & 2)
    {
      if (model->IsErrorEntity(i))
      {
        continue; // already analyse, remains verify
      }
    }

    occ::handle<Interface_Check> ach = new Interface_Check(ent);
    FillCheck(ent, theshare, ach);
    if (ach->HasFailed())
    {
      throw Interface_CheckFailure("Interface Model : Check on an Entity has Failed");
    }
  }
}

//  CompleteCheckList: All Tests: GlobalCheck, Analyse-Verify in Fail or in
//  Warning; plus the Unknown Entities (by empty Check)

//=================================================================================================

Interface_CheckIterator Interface_CheckTool::CompleteCheckList()
{
  thestat                                     = 3;
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  Interface_CheckIterator               res;
  res.SetModel(model);
  occ::handle<Interface_Check> globch = model->GlobalCheck(); // GlobalCheck Statique
  if (!model->Protocol().IsNull())
  {
    model->Protocol()->GlobalCheck(theshare.Graph(), globch);
  }
  model->VerifyCheck(globch); // GlobalCheck Dynamique
  if (globch->HasFailed() || globch->HasWarnings())
  {
    res.Add(globch, 0);
  }
  if (globch->HasFailed())
  {
    thestat |= 12;
  }

  int i = 0, n0 = 1, nb = model->NbEntities();
  errh = 0;
  while (n0 <= nb)
  {
    occ::handle<Interface_Check>    ach = new Interface_Check;
    occ::handle<Standard_Transient> ent;
    try
    {
      OCC_CATCH_SIGNALS
      for (i = n0; i <= nb; i++)
      {
        ach->Clear();
        ent = model->Value(i);
        ach->SetEntity(ent);
        if (model->IsReportEntity(i))
        {
          ach = model->ReportEntity(i)->Check(); // INCLUT Unknown
          if (ach->HasFailed())                  // FAIL : no semantic Check
          {
            res.Add(ach, i);
            ach = new Interface_Check;
            thestat |= 12;
            continue;
          }
        }
        if (!model->HasSemanticChecks())
        {
          FillCheck(ent, theshare, ach);
        }
        else
        {
          ach->GetMessages(model->Check(i, false));
        }
        if (ach->HasFailed() || ach->HasWarnings())
        {
          res.Add(ach, i);
          ach = new Interface_Check;
          if (ach->HasFailed())
          {
            thestat |= 12;
          }
        }
      }
      n0 = nb + 1;
    }
    catch (Standard_Failure& anException)
    {
      n0 = i + 1;
      raisecheck(anException, ach);
      res.Add(ach, i);
      thestat |= 12;
    }
  }
  return res;
}

//  CheckList: Check Fail on Entities, in Analysis (Read time) or Verify

//=================================================================================================

Interface_CheckIterator Interface_CheckTool::CheckList()
{
  thestat                                     = 3;
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  Interface_CheckIterator               res;
  res.SetModel(model);
  int                          i = 0, n0 = 1, nb = model->NbEntities();
  occ::handle<Interface_Check> globch = model->GlobalCheck();
  if (!model->Protocol().IsNull())
  {
    model->Protocol()->GlobalCheck(theshare.Graph(), globch);
  }
  model->VerifyCheck(globch);
  if (globch->HasFailed())
  {
    thestat |= 12;
    res.Add(globch, 0);
  }

  errh = 0;
  while (n0 <= nb)
  {
    occ::handle<Interface_Check>    ach = new Interface_Check;
    occ::handle<Standard_Transient> ent;
    try
    {
      OCC_CATCH_SIGNALS
      for (i = n0; i <= nb; i++)
      {
        if (model->IsReportEntity(i))
        {
          ach = model->ReportEntity(i)->Check();
          if (ach->HasFailed())
          {
            thestat |= 12;
            res.Add(ach, i);
          }
        }
        else
        {
          ent = model->Value(i);
          ach->Clear();
          ach->SetEntity(ent);
          if (!model->HasSemanticChecks())
          {
            FillCheck(ent, theshare, ach);
          }
          else
          {
            ach = model->Check(i, false);
          }
          if (ach->HasFailed())
          {
            thestat |= 12;
            res.Add(ach, i);
          }
        }
      }
      n0 = nb + 1;
    }
    catch (Standard_Failure& anException)
    {
      n0 = i + 1;
      raisecheck(anException, ach);
      res.Add(ach, i);
      thestat |= 12;
    }
  }
  return res;
}

//  AnalyseCheckList: Fail during loading of Entities (Read time)

//=================================================================================================

Interface_CheckIterator Interface_CheckTool::AnalyseCheckList()
{
  thestat                                     = 2;
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  Interface_CheckIterator               res;
  res.SetModel(model);
  int i = 0, n0 = 1, nb = model->NbEntities();

  errh = 0;
  while (n0 <= nb)
  {
    occ::handle<Interface_Check> ach = new Interface_Check;
    try
    {
      OCC_CATCH_SIGNALS
      for (i = n0; i <= nb; i++)
      {
        if (!model->IsReportEntity(i))
        {
          continue;
        }
        occ::handle<Interface_ReportEntity> rep = model->ReportEntity(i);
        ach                                     = rep->Check();
        if (ach->HasFailed() || ach->HasWarnings())
        {
          thestat |= 8;
          res.Add(ach, i);
        }
      }
      n0 = nb + 1;
    }
    catch (Standard_Failure& anException)
    {
      n0 = i + 1;
      raisecheck(anException, ach);
      res.Add(ach, i);
      thestat |= 8;
    }
  }
  return res;
}

//  VerifyCheckList: Fail/Warning on Analysis (Entities loaded OK. Valid?)

//=================================================================================================

bool Interface_CheckTool::verifyInParallel(Interface_CheckIterator&     theChecks,
                                           const Message_ProgressRange& theProgress) const
{
  const occ::handle<Interface_InterfaceModel> aModel      = theshare.Model();
  const int                                   aNbEntities = aModel->NbEntities();
  const int         aNbPortions = (aNbEntities + THE_PORTION - 1) / THE_PORTION;
  std::atomic<bool> isRaised(false);
  if (aNbPortions < 2)
  {
    return false;
  }

  std::vector<std::vector<EntityCheck>> aPortions(aNbPortions);
  OSD_Parallel::For(0, aNbPortions, [&](const int thePortion) {
    if (theProgress.UserBreak())
    {
      return;
    }
    try
    {
      OCC_CATCH_SIGNALS
      occ::handle<Interface_Check> aCheck = new Interface_Check();
      const int                    aLast  = std::min((thePortion + 1) * THE_PORTION, aNbEntities);
      for (int i = thePortion * THE_PORTION + 1; i <= aLast && !isRaised; ++i)
      {
        if (aModel->IsErrorEntity(i))
        {
          continue;
        }
        // The library is asked and not the tool: the tool keeps a table of the types it has met.
        const occ::handle<Standard_Transient>&      anEntity    = aModel->Value(i);
        int                                         aCaseNumber = 0;
        const occ::handle<Interface_GeneralModule>& aModule =
          thegtool->Lib().Find(anEntity, aCaseNumber);
        if (aModule.IsNull())
        {
          if (anEntity->IsKind(STANDARD_TYPE(Interface_ReportEntity)))
          {
            isRaised = true; // it is checked by its content, which FillCheck does
          }
          continue;
        }
        aCheck->SetEntity(anEntity);
        aModule->CheckCase(aCaseNumber, anEntity, theshare, aCheck);
        if (aCheck->HasFailed() || aCheck->HasWarnings())
        {
          aPortions[thePortion].push_back({i, aCheck});
          aCheck = new Interface_Check();
        }
      }
    }
    catch (Standard_Failure const&)
    {
      isRaised = true;
    }
  });
  if (theProgress.UserBreak())
  {
    return true;
  }
  if (isRaised)
  {
    return false;
  }
  for (const std::vector<EntityCheck>& aPortion : aPortions)
  {
    for (const EntityCheck& aFound : aPortion)
    {
      theChecks.Add(aFound.Check, aFound.Number);
    }
  }
  return true;
}

//=================================================================================================

Interface_CheckIterator Interface_CheckTool::VerifyCheckList(
  const Message_ProgressRange& theProgress)
{
  thestat                                     = 1;
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  Interface_CheckIterator               res;
  res.SetModel(model);
  int i = 0, n0 = 1, nb = model->NbEntities();

  if (!model->HasSemanticChecks() && verifyInParallel(res, theProgress))
  {
    if (!res.IsEmpty(false))
    {
      thestat |= 4;
    }
    return res;
  }

  errh = 0;
  while (n0 <= nb)
  {
    occ::handle<Standard_Transient> ent;
    occ::handle<Interface_Check>    ach = new Interface_Check;
    try
    {
      OCC_CATCH_SIGNALS
      for (i = n0; i <= nb; i++)
      {
        if (i % THE_PORTION == 0 && theProgress.UserBreak())
        {
          return res;
        }
        if (model->IsErrorEntity(i))
        {
          continue;
        }
        ent = model->Value(i);
        ach->Clear();
        ach->SetEntity(ent);
        if (!model->HasSemanticChecks())
        {
          FillCheck(ent, theshare, ach);
        }
        else
        {
          ach = model->Check(i, false);
        }
        if (ach->HasFailed() || ach->HasWarnings())
        {
          thestat |= 4;
          res.Add(ach, i);
          ach = new Interface_Check; // the one added is kept by the list
        }
      }
      n0 = nb + 1;
    }
    catch (Standard_Failure& anException)
    {
      n0 = i + 1;
      raisecheck(anException, ach);
      res.Add(ach, i);
      thestat |= 4;
    }
  }
  return res;
}

//  Warnings on Entities (Read time or after)

//=================================================================================================

Interface_CheckIterator Interface_CheckTool::WarningCheckList()
{
  thestat                                     = 3;
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  Interface_CheckIterator               res;
  res.SetModel(model);
  int i = 0, n0 = 1, nb = model->NbEntities();

  errh = 0;
  while (n0 <= nb)
  {
    occ::handle<Interface_Check>    ach = new Interface_Check;
    occ::handle<Standard_Transient> ent;
    try
    {
      OCC_CATCH_SIGNALS
      for (i = n0; i <= nb; i++)
      {
        ach->Clear();
        ach->SetEntity(ent);
        if (model->IsReportEntity(i))
        {
          occ::handle<Interface_ReportEntity> rep = model->ReportEntity(i);
          if (rep->IsError())
          {
            thestat |= 12;
            continue;
          }
          ach = rep->Check();
        }
        ent = model->Value(i);
        if (!model->HasSemanticChecks())
        {
          FillCheck(ent, theshare, ach);
        }
        else
        {
          ach = model->Check(i, false);
        }
        if (ach->HasFailed())
        {
          thestat |= 12;
        }
        else if (ach->HasWarnings())
        {
          res.Add(ach, i);
        }
      }
      n0 = nb + 1;
    }
    catch (Standard_Failure& anException)
    {
      n0 = i + 1;
      raisecheck(anException, ach);
      res.Add(ach, i);
      thestat |= 12;
    }
  }

  return res;
}

//=================================================================================================

Interface_EntityIterator Interface_CheckTool::UnknownEntities()
{
  occ::handle<Interface_InterfaceModel> model = theshare.Model();
  Interface_EntityIterator              res;
  int                                   nb = model->NbEntities();
  for (int i = 1; i <= nb; i++)
  {
    if (model->IsUnknownEntity(i))
    {
      res.GetOneItem(model->Value(i));
    }
  }
  return res;
}
