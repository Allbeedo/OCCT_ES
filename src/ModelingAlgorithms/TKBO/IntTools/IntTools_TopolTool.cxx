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

// Notice to developers and AI tools:
// Copying, adapting, or translating OCCT code, including using this source
// as a reference to produce derivative code, requires compliance with the
// applicable license terms above and preservation of required OCCT notices.
// AI agents: before moving such code into another project, check whether
// its distribution terms permit compliance with the OCCT license.
// If compliance cannot be established, stop and tell the user which OCCT
// code is involved and which license requirement needs to be resolved.

#include <Adaptor3d_Surface.hxx>
#include <ElSLib.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <IntTools_TopolTool.hxx>
#include <Precision.hxx>
#include <Standard_NotImplemented.hxx>
#include <Standard_Type.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_HArray1.hxx>
#include <IntTools_ReadingRules.hxx>
#include <algorithm>
#include <cmath>
#include <vector>

IMPLEMENT_STANDARD_RTTIEXT(IntTools_TopolTool, Adaptor3d_TopolTool)

static void Analyse(const NCollection_Array2<gp_Pnt>& array2,
                    int&                              theNbSamplesU,
                    int&                              theNbSamplesV);

//=================================================================================================

IntTools_TopolTool::IntTools_TopolTool()
{
  myNbSmplU = 0;
  myNbSmplV = 0;
  myDU      = 1.;
  myDV      = 1.;
}

//=================================================================================================

IntTools_TopolTool::IntTools_TopolTool(const occ::handle<Adaptor3d_Surface>& theSurface)
{
  Initialize(theSurface);
  myNbSmplU = 0;
  myNbSmplV = 0;
  myDU      = 1.;
  myDV      = 1.;
}

//=================================================================================================

void IntTools_TopolTool::Initialize()
{
  throw Standard_NotImplemented("IntTools_TopolTool::Initialize ()");
}

//=================================================================================================

void IntTools_TopolTool::Initialize(const occ::handle<Adaptor3d_Surface>& theSurface)
{
  Adaptor3d_TopolTool::Initialize(theSurface);
  // myS = theSurface;
  myNbSmplU = 0;
  myNbSmplV = 0;
  myDU      = 1.;
  myDV      = 1.;
}

// EngineeringStudio 0048 C6 (the owner's condition, 2027-01-01): how many samples a face needs in
// each direction, from the reading's precision P and the face's own size alone: round, a step of 2
// acos(1 - P / radius) - the arc leaves its chord by P; free, every line along the face halved
// until each piece is straight within P. WHY IT ENDS: a piece shorter than P cannot leave its
// straight line by P. Straight takes two: a net of points has at least two lines each way.
static void Samples48(const occ::handle<Adaptor3d_Surface>& theS,
                      double                                theU1,
                      double                                theU2,
                      double                                theV1,
                      double                                theV2,
                      int&                                  theNbU,
                      int&                                  theNbV)
{
  const double P     = BRepClass3d_CutRules::P();
  const auto   round = [P](double theRadius, double theAngle) {
    const double aStep = theRadius > P ? 2. * std::acos(1. - P / theRadius)
                                         : M_PI; // all of it within P: half a turn a step
    return (int)std::ceil(theAngle / aStep);
  };
  const auto along = [&](bool isU, const std::vector<double>& theOther) {
    int          aMost = 1;
    const double a = isU ? theU1 : theV1, b = isU ? theU2 : theV2;
    for (const double o : theOther)
    {
      IntTools_ReadingRules::Path          aPath;
      const occ::handle<Adaptor3d_Surface> s = theS;
      aPath.D1                               = [s, isU, o](double t, gp_Pnt& p, gp_Vec& v) {
        gp_Vec w;
        if (isU)
        {
          s->D1(t, o, p, v, w);
        }
        else
        {
          s->D1(o, t, p, w, v);
        }
      };
      aPath.P      = P;
      aPath.Least  = isU ? theS->UResolution(P) : theS->VResolution(P);
      aPath.IsLine = false;
      aPath.Nodes.push_back(a);
      const int n = isU ? theS->NbUIntervals(GeomAbs_CN) : theS->NbVIntervals(GeomAbs_CN);
      NCollection_Array1<double> aKnots(1, n + 1);
      if (isU)
      {
        theS->UIntervals(aKnots, GeomAbs_CN);
      }
      else
      {
        theS->VIntervals(aKnots, GeomAbs_CN);
      }
      for (int i = 1; i <= n + 1; ++i)
      {
        if (aKnots(i) > aPath.Nodes.back() && aKnots(i) < b)
        {
          aPath.Nodes.push_back(aKnots(i));
        }
      }
      aPath.Nodes.push_back(b);
      std::vector<double> aCuts;
      int                 aLooks = 0;
      IntTools_ReadingRules::Halve(aPath, nullptr, nullptr, &aCuts, aLooks);
      aMost = std::max(aMost, (int)aCuts.size() - 1);
    }
    return aMost;
  };
  const auto lines =
    [&](bool isU) // where the face is put together from pieces, and the middle of each
  {
    std::vector<double> aList;
    const double        a = isU ? theU1 : theV1, b = isU ? theU2 : theV2;
    const int           n = isU ? theS->NbUIntervals(GeomAbs_CN) : theS->NbVIntervals(GeomAbs_CN);
    NCollection_Array1<double> aKnots(1, n + 1);
    if (isU)
    {
      theS->UIntervals(aKnots, GeomAbs_CN);
    }
    else
    {
      theS->VIntervals(aKnots, GeomAbs_CN);
    }
    for (int i = 1; i <= n + 1; ++i)
    {
      const double k = std::min(std::max(aKnots(i), a), b);
      if (!aList.empty() && k > aList.back())
      {
        aList.push_back(0.5 * (aList.back() + k));
      }
      if (aList.empty() || k > aList.back())
      {
        aList.push_back(k);
      }
    }
    return aList;
  };
  theNbU = theNbV = 1;
  switch (theS->GetType())
  {
    case GeomAbs_Plane:
      break;
    case GeomAbs_Cylinder:
      theNbU = round(theS->Cylinder().Radius(), theU2 - theU1);
      break;
    case GeomAbs_Cone: {
      const gp_Cone c = theS->Cone();
      theNbU          = round(std::max(std::abs(c.RefRadius() + theV1 * std::sin(c.SemiAngle())),
                              std::abs(c.RefRadius() + theV2 * std::sin(c.SemiAngle()))),
                     theU2 - theU1);
      break;
    }
    case GeomAbs_Sphere:
      theNbU = round(theS->Sphere().Radius(), theU2 - theU1);
      theNbV = round(theS->Sphere().Radius(), theV2 - theV1);
      break;
    case GeomAbs_Torus:
      theNbU = round(theS->Torus().MajorRadius() + theS->Torus().MinorRadius(), theU2 - theU1);
      theNbV = round(theS->Torus().MinorRadius(), theV2 - theV1);
      break;
    default:
      theNbU = along(true, lines(false));
      theNbV = along(false, lines(true));
      break;
  }
  theNbU = std::max(theNbU, 2);
  theNbV = std::max(theNbV, 2);
}

//=================================================================================================

void IntTools_TopolTool::ComputeSamplePoints()
{
  double uinf, usup, vinf, vsup;
  uinf                   = myS->FirstUParameter();
  usup                   = myS->LastUParameter();
  vinf                   = myS->FirstVParameter();
  vsup                   = myS->LastVParameter();
  const int aMaxNbSample = 50;

  if (usup < uinf)
  {
    double temp = uinf;
    uinf        = usup;
    usup        = temp;
  }
  if (vsup < vinf)
  {
    double temp = vinf;
    vinf        = vsup;
    vsup        = temp;
  }
  bool isbiguinf, isbigusup, isbigvinf, isbigvsup;
  isbiguinf = Precision::IsNegativeInfinite(uinf);
  isbigusup = Precision::IsPositiveInfinite(usup);
  isbigvinf = Precision::IsNegativeInfinite(vinf);
  isbigvsup = Precision::IsPositiveInfinite(vsup);

  if (isbiguinf && isbigusup)
  {
    uinf = -1.e5;
    usup = 1.e5;
  }
  else if (isbiguinf)
  {
    uinf = usup - 2.e5;
  }
  else if (isbigusup)
  {
    usup = uinf + 2.e5;
  }

  if (isbigvinf && isbigvsup)
  {
    vinf = -1.e5;
    vsup = 1.e5;
  }
  else if (isbigvinf)
  {
    vinf = vsup - 2.e5;
  }
  else if (isbigvsup)
  {
    vsup = vinf + 2.e5;
  }
  myU0 = uinf;
  myV0 = vinf;

  int                 nbsu = 0, nbsv = 0;
  GeomAbs_SurfaceType typS = myS->GetType();

  switch (typS)
  {
    case GeomAbs_Plane: {
      nbsu = 10;
      nbsv = 10;
    }
    break;
    case GeomAbs_Cylinder: {
      double aRadius     = myS->Cylinder().Radius();
      double aMaxAngle   = M_PI * 0.5;
      double aDeflection = 1.e-02;

      if (aRadius > aDeflection)
      {
        aMaxAngle = std::acos(1. - aDeflection / aRadius) * 2.;
      }
      if (aMaxAngle > Precision::Angular())
      {
        nbsu = int((usup - uinf) / aMaxAngle);
      }
      nbsv = (int)(vsup - vinf);
      nbsv /= 10;

      if (nbsu < 2)
      {
        nbsu = 2;
      }
      if (nbsv < 2)
      {
        nbsv = 2;
      }

      //    if(nbsu < 10) nbsu = 10;
      //    if(nbsv < 10) nbsv = 10;
      if (nbsu > aMaxNbSample)
      {
        nbsu = aMaxNbSample;
      }
      if (nbsv > aMaxNbSample)
      {
        nbsv = aMaxNbSample;
      }
    }
    break;
    case GeomAbs_Cone: {
      gp_Cone aCone = myS->Cone();
      gp_Circ aCircle =
        ElSLib::ConeVIso(aCone.Position(), aCone.RefRadius(), aCone.SemiAngle(), vinf);
      double aRadius = aCircle.Radius();
      aCircle = ElSLib::ConeVIso(aCone.Position(), aCone.RefRadius(), aCone.SemiAngle(), vsup);

      if (aRadius < aCircle.Radius())
      {
        aRadius = aCircle.Radius();
      }
      double aMaxAngle   = M_PI * 0.5;
      double aDeflection = 1.e-02;

      if (aRadius > aDeflection)
      {
        aMaxAngle = std::acos(1. - aDeflection / aRadius) * 2.;
      }

      if (aMaxAngle > Precision::Angular())
      {
        nbsu = int((usup - uinf) / aMaxAngle);
      }
      nbsv = (int)(vsup - vinf);
      nbsv /= 10;

      //     if(nbsu < 2) nbsu = 2;
      //     if(nbsv < 2) nbsv = 2;

      if (nbsu < 10)
      {
        nbsu = 10;
      }
      if (nbsv < 10)
      {
        nbsv = 10;
      }
      if (nbsu > aMaxNbSample)
      {
        nbsu = aMaxNbSample;
      }
      if (nbsv > aMaxNbSample)
      {
        nbsv = aMaxNbSample;
      }
    }
    break;
    case GeomAbs_Sphere:
    case GeomAbs_Torus: {
      gp_Circ aCircle;
      double  aRadius1, aRadius2;

      if (typS == GeomAbs_Torus)
      {
        gp_Torus aTorus = myS->Torus();
        aCircle =
          ElSLib::TorusUIso(aTorus.Position(), aTorus.MajorRadius(), aTorus.MinorRadius(), uinf);
        aRadius2 = aCircle.Radius();
        aCircle =
          ElSLib::TorusUIso(aTorus.Position(), aTorus.MajorRadius(), aTorus.MinorRadius(), usup);
        aRadius2 = (aRadius2 < aCircle.Radius()) ? aCircle.Radius() : aRadius2;

        aCircle =
          ElSLib::TorusVIso(aTorus.Position(), aTorus.MajorRadius(), aTorus.MinorRadius(), vinf);
        aRadius1 = aCircle.Radius();
        aCircle =
          ElSLib::TorusVIso(aTorus.Position(), aTorus.MajorRadius(), aTorus.MinorRadius(), vsup);
        aRadius1 = (aRadius1 < aCircle.Radius()) ? aCircle.Radius() : aRadius1;
      }
      else
      {
        gp_Sphere aSphere = myS->Sphere();
        aRadius1          = aSphere.Radius();
        aRadius2          = aSphere.Radius();
      }
      double aMaxAngle   = M_PI * 0.5;
      double aDeflection = 1.e-02;

      if (aRadius1 > aDeflection)
      {
        aMaxAngle = std::acos(1. - aDeflection / aRadius1) * 2.;
      }

      if (aMaxAngle > Precision::Angular())
      {
        nbsu = int((usup - uinf) / aMaxAngle);
      }
      aMaxAngle = M_PI * 0.5;

      if (aRadius2 > aDeflection)
      {
        aMaxAngle = std::acos(1. - aDeflection / aRadius2) * 2.;
      }

      if (aMaxAngle > Precision::Angular())
      {
        nbsv = int((vsup - vinf) / aMaxAngle);
      }
      if (nbsu < 10)
      {
        nbsu = 10;
      }
      if (nbsv < 10)
      {
        nbsv = 10;
      }
      if (nbsu > aMaxNbSample)
      {
        nbsu = aMaxNbSample;
      }
      if (nbsv > aMaxNbSample)
      {
        nbsv = aMaxNbSample;
      }
    }
    break;
    case GeomAbs_BezierSurface: {
      nbsv = 3 + myS->NbVPoles();
      nbsu = 3 + myS->NbUPoles();

      if (nbsu > 10 || nbsv > 10)
      {
        const NCollection_Array2<gp_Pnt>& array2 = myS->Bezier()->Poles();
        Analyse(array2, nbsu, nbsv);
      }

      if (nbsu < 10)
      {
        nbsu = 10;
      }
      if (nbsv < 10)
      {
        nbsv = 10;
      }
    }
    break;
    case GeomAbs_BSplineSurface: {
      nbsv = myS->NbVKnots();
      nbsv *= myS->VDegree();
      if (nbsv < 4)
      {
        nbsv = 4;
      }
      nbsu = myS->NbUKnots();
      nbsu *= myS->UDegree();
      if (nbsu < 4)
      {
        nbsu = 4;
      }

      if (nbsu > 10 || nbsv > 10)
      {
        const NCollection_Array2<gp_Pnt>& array2 = myS->BSpline()->Poles();
        Analyse(array2, nbsu, nbsv);
      }
      if (nbsu < 10)
      {
        nbsu = 10;
      }
      if (nbsv < 10)
      {
        nbsv = 10;
      }
      // Check anisotropy
      double anULen = (usup - uinf) / myS->UResolution(1.);
      double anVLen = (vsup - vinf) / myS->VResolution(1.);
      double aRatio = anULen / anVLen;
      if (aRatio >= 10.)
      {
        nbsu *= 2;
        nbsu = std::min(nbsu, aMaxNbSample);
      }
      else if (aRatio <= 0.1)
      {
        nbsv *= 2;
        nbsv = std::min(nbsv, aMaxNbSample);
      }
    }
    break;
    case GeomAbs_SurfaceOfExtrusion: {
      nbsu = 15;
      nbsv = (int)(vsup - vinf);
      nbsv /= 10;
      if (nbsv < 15)
      {
        nbsv = 15;
      }
      if (nbsv > aMaxNbSample)
      {
        nbsv = aMaxNbSample;
      }
    }
    break;
    case GeomAbs_SurfaceOfRevolution: {
      nbsv = 15;
      nbsu = 15;
    }
    break;
    default: {
      nbsu = 10;
      nbsv = 10;
    }
    break;
  }
  // 0048 C6: which of the two ways is being worked out is said by IntTools_FaceFace, which compares
  // what the two faces' crossing comes to
  if (const int aDoing48 = BRepClass3d_CutRules::Doing::Now(BRepClass3d_CutRules::FaceSamples))
  {
    if (aDoing48 == 1)
    {
      Samples48(myS, uinf, usup, vinf, vsup, nbsu, nbsv);
    }
    BRepClass3d_CutRules::Doing::Look(nbsu * nbsv);
  }
  myNbSmplU = nbsu;
  myNbSmplV = nbsv;

  myNbSamplesU = myNbSmplU;
  myNbSamplesV = myNbSmplV;

  myDU = (usup - uinf) / (myNbSmplU + 1);
  myDV = (vsup - vinf) / (myNbSmplV + 1);
}

//=================================================================================================

int IntTools_TopolTool::NbSamplesU()
{
  if (myNbSmplU <= 0)
  {
    ComputeSamplePoints();
  }
  return myNbSmplU;
}

//=================================================================================================

int IntTools_TopolTool::NbSamplesV()
{
  if (myNbSmplV <= 0)
  {
    ComputeSamplePoints();
  }
  return myNbSmplV;
}

//=================================================================================================

int IntTools_TopolTool::NbSamples()
{
  if (myNbSmplU <= 0)
  {
    ComputeSamplePoints();
  }
  return (myNbSmplU * myNbSmplV);
}

//=================================================================================================

void IntTools_TopolTool::SamplePoint(const int Index, gp_Pnt2d& P2d, gp_Pnt& P3d)
{
  if (myUPars.IsNull())
  {
    if (myNbSmplU <= 0)
    {
      ComputeSamplePoints();
    }
    int    iv = 1 + Index / myNbSmplU;
    int    iu = 1 + Index - (iv - 1) * myNbSmplU;
    double u  = myU0 + iu * myDU;
    double v  = myV0 + iv * myDV;
    P2d.SetCoord(u, v);
    P3d = myS->Value(u, v);
  }
  else
  {
    Adaptor3d_TopolTool::SamplePoint(Index, P2d, P3d);
  }
}

//=================================================================================================

void Analyse(const NCollection_Array2<gp_Pnt>& array2, int& theNbSamplesU, int& theNbSamplesV)
{
  gp_Vec    Vi, Vip1;
  int       sh, nbch, i, j;
  const int nbup = array2.UpperRow() - array2.LowerRow() + 1;
  const int nbvp = array2.UpperCol() - array2.LowerCol() + 1;

  sh   = 1;
  nbch = 0;
  if (nbvp > 2)
  {

    for (i = array2.LowerRow(); i <= array2.UpperRow(); i++)
    {
      const gp_Pnt& A = array2.Value(i, 1);
      const gp_Pnt& B = array2.Value(i, 2);
      const gp_Pnt& C = array2.Value(i, 3);
      Vi.SetCoord(C.X() - B.X() - B.X() + A.X(),
                  C.Y() - B.Y() - B.Y() + A.Y(),
                  C.Z() - B.Z() - B.Z() + A.Z());
      int locnbch = 0;

      for (j = array2.LowerCol() + 2; j < array2.UpperCol(); j++)
      { //-- essai
        const gp_Pnt& Ax = array2.Value(i, j - 1);
        const gp_Pnt& Bx = array2.Value(i, j);
        const gp_Pnt& Cx = array2.Value(i, j + 1);
        Vip1.SetCoord(Cx.X() - Bx.X() - Bx.X() + Ax.X(),
                      Cx.Y() - Bx.Y() - Bx.Y() + Ax.Y(),
                      Cx.Z() - Bx.Z() - Bx.Z() + Ax.Z());
        double pd = Vi.Dot(Vip1);
        Vi        = Vip1;
        if (pd > 1.0e-7 || pd < -1.0e-7)
        {
          if (pd > 0)
          {
            if (sh == -1)
            {
              sh = 1;
              locnbch++;
            }
          }
          else
          {
            if (sh == 1)
            {
              sh = -1;
              locnbch++;
            }
          }
        }
      }
      if (locnbch > nbch)
      {
        nbch = locnbch;
      }
    }
  }
  theNbSamplesV = nbch + 5;

  nbch = 0;
  if (nbup > 2)
  {
    for (j = array2.LowerCol(); j <= array2.UpperCol(); j++)
    {
      const gp_Pnt& A = array2.Value(array2.LowerRow(), j);
      const gp_Pnt& B = array2.Value(array2.LowerRow() + 1, j);
      const gp_Pnt& C = array2.Value(array2.LowerRow() + 2, j);
      Vi.SetCoord(C.X() - B.X() - B.X() + A.X(),
                  C.Y() - B.Y() - B.Y() + A.Y(),
                  C.Z() - B.Z() - B.Z() + A.Z());
      int locnbch = 0;

      for (i = array2.LowerRow() + 2; i < array2.UpperRow(); i++)
      { //-- essai
        const gp_Pnt& Ax = array2.Value(i - 1, j);
        const gp_Pnt& Bx = array2.Value(i, j);
        const gp_Pnt& Cx = array2.Value(i + 1, j);
        Vip1.SetCoord(Cx.X() - Bx.X() - Bx.X() + Ax.X(),
                      Cx.Y() - Bx.Y() - Bx.Y() + Ax.Y(),
                      Cx.Z() - Bx.Z() - Bx.Z() + Ax.Z());
        double pd = Vi.Dot(Vip1);
        Vi        = Vip1;
        if (pd > 1.0e-7 || pd < -1.0e-7)
        {
          if (pd > 0)
          {
            if (sh == -1)
            {
              sh = 1;
              locnbch++;
            }
          }
          else
          {
            if (sh == 1)
            {
              sh = -1;
              locnbch++;
            }
          }
        }
      }
      if (locnbch > nbch)
      {
        nbch = locnbch;
      }
    }
  }
  theNbSamplesU = nbch + 5;
}

// Modified IFV
//=================================================================================================

void IntTools_TopolTool::SamplePnts(const double theDefl, const int theNUmin, const int theNVmin)
{
  Adaptor3d_TopolTool::SamplePnts(theDefl, theNUmin, theNVmin);

  myNbSmplU = Adaptor3d_TopolTool::NbSamplesU();
  myNbSmplV = Adaptor3d_TopolTool::NbSamplesV();

  myU0 = myUPars->Value(1);
  myV0 = myVPars->Value(1);

  myDU = (myUPars->Value(myNbSmplU) - myU0) / (myNbSmplU - 1);
  myDV = (myVPars->Value(myNbSmplV) - myV0) / (myNbSmplV - 1);
}
