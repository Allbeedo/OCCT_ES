// EngineeringStudio 0039 (the owner's conditions, 2026-12-30): places where building a solid looks
// at a fixed number of points - two chamfers crossing at a corner, free curves, whether a curve on
// a face is a straight line - look, for a drawing reading, as long as a condition asks, made only
// of the tolerance T of the edges and faces, OCCT's precision P (Precision::Confusion) and the
// sizes at hand. Off by default: OCCT's own way, line by line as before. Kept in this package
// because every library that needs it (TKTopAlgo, TKShHealing, TKBO, TKFillet) stands on this one.
#ifndef _BRepClass3d_ReadingRules_HeaderFile
#define _BRepClass3d_ReadingRules_HeaderFile

#include <Standard_Macro.hxx>

//! mode 0 off; 1 the conditions; 2 both, compared, the old result used; 3 both, compared, the
//! conditions' result used. For the calling thread.
extern "C" Standard_EXPORT void BRepClass3d_SetReadingRules(double thePrecisionMm, int theMode);

// C1, inside or outside a solid, was taken back (2026-12-30, x480): slower than OCCT's ten places a
// face, and answers that differed.
class BRepClass3d_ReadingRules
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
    CornerCrossing = 2,
    FreeCurve      = 3,
    StraightLine   = 4
  };

  struct Value
  {
    double P;
    int    Mode;
  };

  //! What the calling thread builds by; a join's workers take it over from the thread that asked
  //! for the join.
  Standard_EXPORT static Value Current();
  Standard_EXPORT static void  Set(const Value& theValue);

  //! How a place is decided on this thread: Off where ES_SOLID_LEAVE_OUT=<n,n,...> names it.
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
    //! Adds to the looks of the place being worked out.
    Standard_EXPORT static void Look();
    Standard_EXPORT static int  Looks();
    //! A remark kept for the place's log line (what ended the search).
    Standard_EXPORT static void        Note(const char* theFormat, ...);
    Standard_EXPORT static const char* Noted();

  private:
    int myRule, myBefore, myLooks;
  };

  //! The time and the looks one place takes, the new way and the old: said in ES_DBG_SOLID=<file>
  //! and added up.
  class Record
  {
  public:
    Standard_EXPORT explicit Record(int theRule);
    Standard_EXPORT void NewDone();
    Standard_EXPORT void OldDone();
    Standard_EXPORT void Say(bool theSame, const char* theFormat, ...);
    int                  NewLooks, OldLooks;

  private:
    int    myRule;
    double myStart, myNew, myOld;
  };
};

#endif
