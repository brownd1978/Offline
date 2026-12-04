#ifndef Mu2eKinKal_StrawMaterialScale_hh
#define Mu2eKinKal_StrawMaterialScale_hh
//
//  MaterialScale payload type read only by KKStrawXing, so that track-level straw material corrections
//  (see StrawMaterialUpdater) don't affect other material crossings (IPA, ST, CRV, calorimeter)
//
#include "KinKal/Detector/MaterialScale.hh"
namespace mu2e {
  struct StrawMaterialScale : public KinKal::MaterialScale {};
}
#endif
