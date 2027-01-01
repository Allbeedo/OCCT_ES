// EngineeringStudio 0048 (the owner's conditions, 2027-01-01): places a cut goes through that look
// at a fixed number of points, or go on without an end of their own, look, for a drawing reading,
// as long as a condition asks, made only of the reading's precision P, the tolerance T of the edges
// joined, OCCT's own accuracy (Precision::Confusion) and the sizes at hand. Off by default: OCCT's
// own way, line by line as before. And how long every stage of a cut takes. Kept in this package
// because the libraries that need it (TKShHealing, TKBO) stand on this one.
#ifndef _BRepClass3d_CutRules_HeaderFile
#define _BRepClass3d_CutRules_HeaderFile

#include <Standard_Macro.hxx>

//! mode 0 off; 1 the conditions; 2 both, compared, the old result used; 3 both, compared, the
//! conditions' result used. For the calling thread.
extern "C" Standard_EXPORT void BRepClass3d_SetCutRules(double thePrecisionMm, int theMode);

class BRepClass3d_CutRules
{
public:
  enum
  {
    Off       = 0,
    Condition = 1,
    Compare   = 2,
    Beside    = 3
  };

  enum
  {
    Outline     = 1,
    PointEdge   = 2,
    InsideFace  = 3,
    Direction   = 4,
    CurveOnFace = 5,
    FaceSamples = 6,
    Finer       = 7
  };

  struct Value
  {
    double P;
    int    Mode;
  };

  //! What the calling thread builds by; a cut's workers take it over from the thread that asked for
  //! the cut.
  Standard_EXPORT static Value Current();
  Standard_EXPORT static void  Set(const Value& theValue);

  static double P() { return Current().P; }

  //! How a place is decided on this thread: Off where ES_CUT_LEAVE_OUT=<n,n,...> names it.
  //! InsideFace is only compared (the owner): never the result used.
  Standard_EXPORT static int Way(int theRule);

  static bool OldToo(int theWay) { return theWay != Condition; }

  static bool UsesNew(int theWay) { return theWay == Condition || theWay == Beside; }

  //! While a place is worked out one of the two ways: 0 none, 1 by the condition, 2 the old way.
  //! The code that does the work is called again within.
  class Doing
  {
  public:
    Standard_EXPORT Doing(int theRule, int theWay);
    Standard_EXPORT ~Doing();
    Standard_EXPORT static int Now(int theRule);
    //! Counted by the work within: 0 where the place was never reached.
    Standard_EXPORT static void      Look(int theNumber = 1);
    Standard_EXPORT static long long Looks();

  private:
    int       myRule, myBefore;
    long long myLooks;
  };

  //! The time and the looks one place takes, the new way and the old: said in ES_DBG_CUT=<file> and
  //! added up.
  class Record
  {
  public:
    Standard_EXPORT explicit Record(int theRule);
    Standard_EXPORT void NewDone();
    Standard_EXPORT void OldDone();
    //! Whether anything is written: only then are the words worth making.
    Standard_EXPORT static bool Said();
    Standard_EXPORT void        Say(bool theSame, const char* theFormat, ...);
    //! Adds to the totals without a line of its own: a place passed many times over.
    Standard_EXPORT void Count(bool theSame);
    long long            NewLooks, OldLooks;

  private:
    int    myRule;
    double myStart, myNew, myOld;
  };

  //! How long each stage of one piece of work takes: a line when it ends, and added up by name over
  //! the process. Nothing at all where the rules are off.
  class Stages
  {
  public:
    Standard_EXPORT explicit Stages(const char* theWork);
    Standard_EXPORT ~Stages();
    //! What has been done since the last stage ended.
    Standard_EXPORT void Done(const char* theStage);
    Standard_EXPORT void Note(const char* theFormat, ...);

  private:
    Stages(const Stages&);
    Stages& operator=(const Stages&);
    struct Data;
    Data* myData;
  };
};

//! The stages for a caller that finds this library's function at run time.
extern "C" Standard_EXPORT void* BRepClass3d_CutStagesBegin(const char* theWork);
extern "C" Standard_EXPORT void  BRepClass3d_CutStagesDone(void* theStages, const char* theStage);
extern "C" Standard_EXPORT void  BRepClass3d_CutStagesEnd(void* theStages, const char* theNote);

#endif
