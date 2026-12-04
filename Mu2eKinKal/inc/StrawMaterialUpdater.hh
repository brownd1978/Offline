#ifndef Mu2eKinKal_StrawMaterialUpdater_hh
#define Mu2eKinKal_StrawMaterialUpdater_hh
//
//  Track-level correction of the straw material effects (see KinKal Fit/TrackUpdater.hh and Detector/MaterialScale.hh).
//  The ionization energy loss (Landau) and multiple scattering distributions of the ~60 thin straw crossings of a track
//  don't add: the most probable loss, its width, and the scattering width of the total are not the sums of the per-crossing
//  values. This updater computes, from the active straw crossings of the track, the factors scaling the per-crossing values
//  so that their sums equal the values for the total material:
//
//   ionization_eloss_    = E_T / sum_i E_i,  E_T = sum_i [MPV_i + xi_i ln(xi_T/xi_i)] + k_loc xi_T  (Landau convolution)
//   ionization_elossvar_ = (k_w xi_T)^2 / sum_i Var_i
//   scatvar_             = sigma^2_LD(total; F_T) / sum_i sigma^2_LD(i; F_i)
//
//  where i runs over the gas, wall and wire crossings of the active straws, xi is the Landau width parameter (DetMaterial::eloss_xi),
//  MPV_i, E_i and Var_i are the per-crossing ionization most probable value, configured (Moyal mean) loss and variance,
//  and sigma^2_LD is the Lynch-Dahl scattering variance, with the total material described by the Lynch-Dahl mixture rule
//  (chic2_T = sum chic2_i, ln chia2_T = sum chic2_i ln chia2_i / chic2_T), and F_T the straw wall material scattering fraction
//  (KinKalGeom SolidScatteringFraction). k_loc = 0 gives the total-thickness MPV, k_loc = 0.5772+ln2 the total-thickness Moyal
//  mean; k_w = 1.7 is the sigma of a Gaussian fit to the Landau core (FWHM = 4.02 xi).
//  The (truncated) radiation energy loss mean and variance are additive, so are not scaled.
//  The factors are stored as a StrawMaterialScale payload in the track's copy of the meta-iteration configuration, which
//  the KKStrawXings read in their first update of the meta-iteration. They are computed from the state at the end of the
//  previous meta-iteration. Straw crossings not yet updated (at the start of a fit, or added by an extension) use the
//  material crossings they will have after their first update.
//
#include "KinKal/Fit/TrackUpdater.hh"
#include "KinKal/Fit/Track.hh"
#include "KinKal/Fit/Config.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawXing.hh"
#include "Offline/Mu2eKinKal/inc/StrawMaterialScale.hh"
#include "Offline/Mu2eKinKal/inc/KKFitSettings.hh"
#include <cmath>
#include <memory>
#include <iostream>
namespace mu2e {
  struct StrawMaterialParams {
    double kloc_ = 0.0; // ionization total loss location, in units of xi_T, WRT the total-thickness MPV
    double kwidth_ = 1.7; // ionization total loss sigma, in units of xi_T
    bool ionization_ = true, ionizationvar_ = true, scatter_ = true; // which factors to compute (otherwise 1)
    unsigned minactive_ = 5; // minimum number of active straw crossings to compute the factors (otherwise all 1)
    int diag_ = 0; // diagnostic printout level
  };

  // summary of the straw material of a track, used to compute the scale factors
  struct StrawMaterialSums {
    unsigned nactive_ = 0; // number of active straw crossings
    double xi_ = 0.0, mpv_ = 0.0, eloss_ = 0.0, elossvar_ = 0.0; // ionization sums: xi, MPV, energy loss, variance (MeV, MeV^2)
    double mpvcorr_ = 0.0; // sum_i xi_i ln(xi_T/xi_i)
    double chic2_ = 0.0, chic2lnchia2_ = 0.0; // Lynch-Dahl mixture sums
    double scatvar_ = 0.0; // sum of per-crossing scattering variances
    double scatfrac_ = -1.0; // scattering fraction for the total
    double totalScatterVar() const; // Lynch-Dahl variance of the total
  };

  template <class KTRAJ> class StrawMaterialUpdater : public KinKal::TrackUpdater<KTRAJ> {
    public:
      using KKSTRAWXING = KKStrawXing<KTRAJ>;
      explicit StrawMaterialUpdater(StrawMaterialParams const& params) : params_(params) {}
      void update(KinKal::Track<KTRAJ> const& track, KinKal::MetaIterConfig& miconfig) const override;
      // compute the scale from the track straw crossings; also used for diagnostics
      StrawMaterialScale materialScale(KinKal::Track<KTRAJ> const& track, KinKal::MetaIterConfig const& miconfig, StrawMaterialSums& sums) const;
      auto const& params() const { return params_; }
    private:
      StrawMaterialParams params_;
  };

  namespace StrawMaterial {
    // Lynch-Dahl constants, as in KinKal DetMaterial
    constexpr double chic2c = 1.57e1, chia2c1 = 2.007e-5, chia2c2 = 3.34, alpha = 1.0/137.036;
    // Lynch-Dahl variance for the given chi_c^2, chi_a^2 and scattering fraction (see DetMaterial::scatterAngleVar)
    inline double lynchDahlVar(double chic2, double chia2, double scatfrac) {
      if(chic2 <= 0.0 || chia2 <= 0.0 || scatfrac >= 1.0) return 0.0;
      double v = 0.5*chic2/(chia2*(1.0-scatfrac));
      return std::max(0.0,chic2*((1.0+v)*std::log(1.0+v)/v - 1.0)/(1.0+scatfrac*scatfrac));
    }
  }

  inline double StrawMaterialSums::totalScatterVar() const {
    if(chic2_ <= 0.0) return 0.0;
    return StrawMaterial::lynchDahlVar(chic2_,std::exp(chic2lnchia2_/chic2_),scatfrac_);
  }

  template <class KTRAJ> StrawMaterialScale StrawMaterialUpdater<KTRAJ>::materialScale(KinKal::Track<KTRAJ> const& track,
      KinKal::MetaIterConfig const& miconfig, StrawMaterialSums& sums) const {
    using MatEnv::DetMaterial;
    using StrawMaterial::chic2c; using StrawMaterial::chia2c1; using StrawMaterial::chia2c2; using StrawMaterial::alpha;
    sums = StrawMaterialSums();
    StrawMaterialScale scale;
    // the straw crossing configuration of this meta-iteration, used for crossings not yet updated
    auto const* sxconfig = miconfig.findUpdater<StrawXingUpdater>();
    // per-crossing xi values, needed after xi_T is known
    struct XiMpv { double xi_; double mpv_; };
    std::vector<XiMpv> ximpv;
    std::vector<KinKal::MaterialXing> nextxings;
    for(auto const& exing : track.exings()){
      auto const* sxing = dynamic_cast<KKSTRAWXING const*>(exing.get());
      if(sxing == nullptr || !sxing->active()) continue;
      auto const* mxings = &sxing->matXings();
      if(mxings->empty()){ // not yet updated: use the crossings it will have after its first update
        auto const& sxc = sxconfig != nullptr ? *sxconfig : sxing->config();
        if(sxc.nsig_ < 0.0) continue;
        nextxings.clear();
        sxing->strawMaterial().findXings(sxing->closestApproach().tpData(),sxc.nsig_,nextxings);
        mxings = &nextxings;
      }
      if(mxings->empty()) continue;
      ++sums.nactive_;
      if(sums.scatfrac_ < 0.0) sums.scatfrac_ = sxing->strawMaterial().wallMaterial().scatterFraction();
      auto const& ref = sxing->referenceTrajectory();
      double mom = ref.momentum(), mass = ref.mass();
      double beta = DetMaterial::particleBeta(mom,mass);
      double invpb2 = 1.0/(mom*mom*beta*beta);
      for(auto const& mx : *mxings){
        auto const& dmat = mx.dmat_;
        double plen = std::fabs(mx.plen_);
        double xi = dmat.eloss_xi(beta,plen);
        double mpv = -dmat.ionizationEnergyLossMPV(mom,plen,mass); // losses as positive values
        ximpv.push_back({xi,mpv});
        sums.xi_ += xi;
        sums.mpv_ += mpv;
        sums.eloss_ += -dmat.ionizationEnergyLoss(mom,plen,mass);
        sums.elossvar_ += dmat.ionizationEnergyLossVar(mom,plen,mass);
        sums.scatvar_ += dmat.scatterAngleVar(mom,plen,mass);
        double z = dmat.zeff();
        double chic2 = chic2c*z*(z+1.0)/dmat.aeff()*plen*dmat.density()*invpb2;
        double chia2 = chia2c1*std::pow(z,2.0/3.0)*(1.0 + chia2c2*std::pow(z*alpha,2)/(beta*beta))/(mom*mom);
        sums.chic2_ += chic2;
        sums.chic2lnchia2_ += chic2*std::log(chia2);
      }
    }
    if(sums.nactive_ >= params_.minactive_ && sums.xi_ > 0.0){
      for(auto const& xm : ximpv) if(xm.xi_ > 0.0) sums.mpvcorr_ += xm.xi_*std::log(sums.xi_/xm.xi_);
      if(params_.ionization_ && sums.eloss_ > 0.0)
        scale.ionization_eloss_ = (sums.mpv_ + sums.mpvcorr_ + params_.kloc_*sums.xi_)/sums.eloss_;
      if(params_.ionizationvar_ && sums.elossvar_ > 0.0)
        scale.ionization_elossvar_ = std::pow(params_.kwidth_*sums.xi_,2)/sums.elossvar_;
      double totscat = sums.totalScatterVar();
      if(params_.scatter_ && sums.scatvar_ > 0.0 && totscat > 0.0)
        scale.scatvar_ = totscat/sums.scatvar_;
    }
    return scale;
  }

  template <class KTRAJ> void StrawMaterialUpdater<KTRAJ>::update(KinKal::Track<KTRAJ> const& track, KinKal::MetaIterConfig& miconfig) const {
    StrawMaterialSums sums;
    auto scale = materialScale(track,miconfig,sums);
    // always replace, so that a default scale resets any previous one
    miconfig.replaceUpdater(std::any(scale));
    if(params_.diag_ > 0){
      std::cout << "StrawMaterialUpdater meta-iteration temperature " << miconfig.temperature() << " nactive " << sums.nactive_
        << " xi_T " << sums.xi_ << " sum MPV " << sums.mpv_ << " MPV corr " << sums.mpvcorr_ << " sum Eloss " << sums.eloss_
        << " sum Var " << sums.elossvar_ << " sum scatvar " << sums.scatvar_ << " total scatvar " << sums.totalScatterVar()
        << " F_T " << sums.scatfrac_ << " : " << static_cast<KinKal::MaterialScale const&>(scale) << std::endl;
    }
  }

  namespace Mu2eKinKal {
    // add a StrawMaterialUpdater to the meta-iterations of a fit configuration, as specified by the (optional) fhicl settings
    template <class KTRAJ> void addStrawMaterialUpdater(KinKalConfig const& fconfig, KinKal::Config& config) {
      auto smconfigopt = fconfig.strawMaterial();
      if(!smconfigopt || !smconfigopt->enable()) return;
      auto const& smconfig = *smconfigopt;
      StrawMaterialParams params;
      params.kloc_ = smconfig.ionizationLocation();
      params.kwidth_ = smconfig.ionizationWidth();
      params.ionization_ = smconfig.ionization();
      params.ionizationvar_ = smconfig.ionizationVariance();
      params.scatter_ = smconfig.scattering();
      params.minactive_ = smconfig.minActive();
      params.diag_ = smconfig.diag();
      typename KinKal::TrackUpdater<KTRAJ>::PTR updater = std::make_shared<StrawMaterialUpdater<KTRAJ>>(params);
      for(size_t imeta = smconfig.firstMetaIteration(); imeta < config.schedule_.size(); ++imeta)
        config.schedule_[imeta].addUpdater(std::any(updater));
    }
    // make the KinKal configuration including the (templated) track updaters
    template <class KTRAJ> KinKal::Config makeTrackConfig(KinKalConfig const& fconfig) {
      auto config = makeConfig(fconfig);
      addStrawMaterialUpdater<KTRAJ>(fconfig,config);
      return config;
    }
  }
}
#endif
