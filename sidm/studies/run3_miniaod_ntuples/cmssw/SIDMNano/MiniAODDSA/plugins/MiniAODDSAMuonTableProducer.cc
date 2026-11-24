// Copy of PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc (CMSSW_16_0_10) that can run on MiniAOD.
// The central columns are kept with the central algorithm. Added, per DSA track:
//   ref_  segments and PAT-muon matches from the hits of the track's own TrackExtra (filled only when that extra is
//         available, i.e. on AOD), with the CSC segments counted correctly;
//   ex_   the same algorithm on the hits reached through the displaced PAT muon of the track, accepting its extra
//         only from slimmedDisplacedMuonTrackExtras (as on MiniAOD);
//   rb1_, rb2_, rb3_  segments rebuilt from the segment matches of the displaced PAT muon (all matches; arbitrated
//         ones; arbitrated ones in stations where the hit pattern has valid DT or CSC hits);
//   rb_outerEta/Phi  global position of the propagated track at the matched chamber of the outermost station;
//   the class of the track (1 = S: standalone-only displaced PAT muon with stored hits; 2 = T: global or
//   tracker+standalone displaced PAT muon; 0 = N: anything else), the index and type of its displaced PAT muon,
//   the kinematics of that muon's tracker track, and the DT and CSC station counts of the hit pattern.
// The DSA track is linked to its displaced PAT muon by identical kinematics of the standalone track embedded in the
// PAT muon (pt, eta, phi, charge, chi2, ndof). Where the original reco::Muon is still reachable (AOD), the link
// through its outer-track reference is written as well (dispMuIdxRef) to check the kinematic link.

#include <memory>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"

#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/IPTools/interface/IPTools.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackExtra.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "Geometry/Records/interface/GlobalTrackingGeometryRecord.h"

#include "SIDMNano/MiniAODDSA/interface/MuonSegmentTools.h"

namespace {
  // one set of segment columns: counts, five best PAT-muon matches, outer direction
  struct SegmentColumns {
    std::vector<float> nDT, nCSC, nSeg, outerEta, outerPhi;
    std::vector<float> match[5], matchIdx[5];

    void fill(const std::vector<sidmnano::Segment>* segs,
              const std::vector<pat::Muon>& patMuons,
              float minPositionDiff,
              float oEta = -999,
              float oPhi = -999) {
      std::vector<std::pair<float, float>> matches(5, std::make_pair(-1.0, -1.0));
      if (segs == nullptr) {
        nDT.push_back(-1);
        nCSC.push_back(-1);
        nSeg.push_back(-1);
      } else {
        auto [d, c] = sidmnano::countSegments(*segs);
        nDT.push_back(d);
        nCSC.push_back(c);
        nSeg.push_back(d + c);
        for (unsigned int j = 0; j < patMuons.size() && j < 5; j++) {
          auto [md, mc] = sidmnano::sharedSegments(patMuons[j], *segs, minPositionDiff);
          matches[j] = std::make_pair(md + mc, j);
        }
        std::sort(matches.rbegin(), matches.rend());
      }
      for (int k = 0; k < 5; k++) {
        match[k].push_back(matches[k].first);
        matchIdx[k].push_back(matches[k].second);
      }
      outerEta.push_back(oEta);
      outerPhi.push_back(oPhi);
    }

    void addTo(nanoaod::FlatTable& tab, const std::string& prefix, bool withOuter, const std::string& doc) const {
      tab.addColumn<float>(prefix + "nDTSegments", nDT, "number of DT segments (" + doc + "); -1 if not available");
      tab.addColumn<float>(prefix + "nCSCSegments", nCSC, "number of CSC segments (" + doc + "); -1 if not available");
      tab.addColumn<float>(prefix + "nSegments", nSeg, "number of DT+CSC segments (" + doc + "); -1 if not available");
      for (int k = 0; k < 5; k++) {
        tab.addColumn<float>(prefix + "muonMatch" + std::to_string(k + 1), match[k], "segments shared with muon (" + doc + ")");
        tab.addColumn<float>(prefix + "muonMatch" + std::to_string(k + 1) + "idx", matchIdx[k], "index of that muon");
      }
      if (withOuter) {
        tab.addColumn<float>(prefix + "outerEta", outerEta, "outer eta (" + doc + "); -999 if not available");
        tab.addColumn<float>(prefix + "outerPhi", outerPhi, "outer phi (" + doc + "); -999 if not available");
      }
    }
  };

  bool sameTrack(const reco::Track& a, const reco::Track& b) {
    auto close = [](double x, double y) { return std::abs(x - y) <= 1e-9 * std::max(1.0, std::abs(x)); };
    return a.charge() == b.charge() && close(a.pt(), b.pt()) && close(a.eta(), b.eta()) && close(a.phi(), b.phi()) &&
           close(a.chi2(), b.chi2()) && close(a.ndof(), b.ndof());
  }
}  // namespace

class MiniAODDSAMuonTableProducer : public edm::global::EDProducer<> {
public:
  MiniAODDSAMuonTableProducer(const edm::ParameterSet& iConfig)
      : name_(iConfig.getParameter<std::string>("name")),
        extension_(iConfig.getParameter<bool>("extension")),
        dsaMuonTag_(consumes<std::vector<reco::Track>>(iConfig.getParameter<edm::InputTag>("dsaMuons"))),
        muonTag_(consumes<std::vector<pat::Muon>>(iConfig.getParameter<edm::InputTag>("muons"))),
        displacedMuonTag_(consumes<std::vector<pat::Muon>>(iConfig.getParameter<edm::InputTag>("displacedMuons"))),
        displacedExtrasTag_(
            consumes<reco::TrackExtraCollection>(iConfig.getParameter<edm::InputTag>("displacedMuonTrackExtras"))),
        vtxTag_(consumes<reco::VertexCollection>(iConfig.getParameter<edm::InputTag>("primaryVertex"))),
        bsTag_(consumes<reco::BeamSpot>(iConfig.getParameter<edm::InputTag>("beamspot"))),
        transientTrackBuilderToken_(esConsumes(edm::ESInputTag("", "TransientTrackBuilder"))),
        geometryToken_(esConsumes()) {
    produces<nanoaod::FlatTable>();
  }

  ~MiniAODDSAMuonTableProducer() override {}

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<std::string>("name")->setComment("name of the muon nanoaod::FlatTable");
    desc.add<bool>("extension", false)->setComment("whether the table extends an existing one");
    desc.add<edm::InputTag>("dsaMuons")->setComment("input displaced standalone muon collection");
    desc.add<edm::InputTag>("muons")->setComment("input muon collection (match indices refer to it)");
    desc.add<edm::InputTag>("displacedMuons")->setComment("displaced PAT muons");
    desc.add<edm::InputTag>("displacedMuonTrackExtras")
        ->setComment("TrackExtras stored with the displaced PAT muons; only extras of this product are used for ex_");
    desc.add<edm::InputTag>("primaryVertex")->setComment("input primary vertex collection");
    desc.add<edm::InputTag>("beamspot")->setComment("input beamspot collection");
    descriptions.add("MiniAODDSAMuonTable", desc);
  }

private:
  void produce(edm::StreamID, edm::Event&, edm::EventSetup const&) const override;

  bool passesDisplacedID(const reco::Track& dsaMuon) const;
  std::tuple<int, int> getMatches(const pat::Muon& muon,
                                  const reco::Track& dsaMuon,
                                  float minPositionDiff = 1e-6) const;
  std::tuple<int, int> getSegments(const reco::Track& dsaMuon) const;

  std::string name_;
  bool extension_;
  edm::EDGetTokenT<std::vector<reco::Track>> dsaMuonTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> muonTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> displacedMuonTag_;
  edm::EDGetTokenT<reco::TrackExtraCollection> displacedExtrasTag_;
  edm::EDGetTokenT<reco::VertexCollection> vtxTag_;
  edm::EDGetTokenT<reco::BeamSpot> bsTag_;
  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> transientTrackBuilderToken_;
  edm::ESGetToken<GlobalTrackingGeometry, GlobalTrackingGeometryRecord> geometryToken_;
};

void MiniAODDSAMuonTableProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const {
  float minPositionDiffForMatching = 1e-6;

  auto dsaHandle = iEvent.getHandle(dsaMuonTag_);
  const std::vector<reco::Track>& dsaMuons = *dsaHandle;
  const std::vector<pat::Muon>& patMuons = iEvent.get(muonTag_);
  const std::vector<pat::Muon>& dispMuons = iEvent.get(displacedMuonTag_);
  const edm::ProductID displacedExtrasID = iEvent.getHandle(displacedExtrasTag_).id();

  const reco::VertexCollection& primaryVertices = iEvent.get(vtxTag_);
  const auto& pv = primaryVertices.at(0);
  GlobalPoint primaryVertex(pv.x(), pv.y(), pv.z());

  const reco::BeamSpot& beamSpotInput = iEvent.get(bsTag_);
  const auto& bs = beamSpotInput.position();
  GlobalPoint beamSpot(bs.x(), bs.y(), bs.z());
  reco::Vertex beamSpotVertex(beamSpotInput.position(), beamSpotInput.covariance3D());

  const TransientTrackBuilder& builder = iSetup.getData(transientTrackBuilderToken_);
  const GlobalTrackingGeometry& geometry = iSetup.getData(geometryToken_);

  unsigned int nDSAMuons = dsaMuons.size();
  unsigned int nMuons = patMuons.size();

  // link of the displaced PAT muons to the DSA tracks through the original reco::Muon (AOD only)
  std::vector<int> dispIdxByRef(nDSAMuons, -1);
  bool refLinkAvailable = true;
  for (unsigned int k = 0; k < dispMuons.size(); k++) {
    const auto& orig = dispMuons[k].originalObjectRef();
    if (orig.isNull() || !orig.isAvailable()) {
      refLinkAvailable = false;
      continue;
    }
    const reco::Muon* recoMu = dynamic_cast<const reco::Muon*>(orig.get());
    if (recoMu == nullptr)
      continue;
    reco::TrackRef sa = recoMu->outerTrack();
    if (sa.isNonnull() && sa.id() == dsaHandle.id() && sa.key() < nDSAMuons)
      dispIdxByRef[sa.key()] = k;
  }

  std::vector<float> idx, trkNumPlanes, trkNumHits, trkNumDTHits, trkNumCSCHits, outerEta, outerPhi;

  std::vector<float> dzPV, dzPVErr, dxyPVTraj, dxyPVTrajErr, dxyPVSigned, dxyPVSignedErr, ip3DPVSigned, ip3DPVSignedErr;

  std::vector<float> displacedId;
  std::vector<std::vector<float>> nMatchesPerMuon;
  std::vector<float> muonMatch1, muonMatch1idx, muonMatch2, muonMatch2idx, muonMatch3, muonMatch3idx, muonMatch4,
      muonMatch4idx, muonMatch5, muonMatch5idx;
  std::vector<float> muonDTMatch1, muonDTMatch1idx, muonDTMatch2, muonDTMatch2idx, muonDTMatch3, muonDTMatch3idx;
  std::vector<float> muonCSCMatch1, muonCSCMatch1idx, muonCSCMatch2, muonCSCMatch2idx, muonCSCMatch3, muonCSCMatch3idx;
  std::vector<float> nSegments, nDTSegments, nCSCSegments;

  SegmentColumns refCols, exCols, rbCols[3];
  std::vector<float> refOuterPosEta, refOuterPosPhi, rbOuterEta, rbOuterPhi;
  std::vector<int> rbOuterSubdet, rbOuterStation;
  std::vector<int> dsaClass, dispMuIdx, dispMuIdxRef, dispMuNCand, dispMuType;
  std::vector<float> dispMuPt, dispMuTrkPt, dispMuTrkEta, dispMuTrkPhi;
  std::vector<int> nDTStations, nCSCStations;

  for (unsigned int i = 0; i < nDSAMuons; i++) {
    const reco::Track& dsaMuon = dsaMuons[i];
    idx.push_back(i);

    trkNumPlanes.push_back(dsaMuon.hitPattern().muonStationsWithValidHits());
    trkNumHits.push_back(dsaMuon.hitPattern().numberOfValidMuonHits());
    trkNumDTHits.push_back(dsaMuon.hitPattern().numberOfValidMuonDTHits());
    trkNumCSCHits.push_back(dsaMuon.hitPattern().numberOfValidMuonCSCHits());

    outerEta.push_back(dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable() ? dsaMuon.outerEta() : -999);
    outerPhi.push_back(dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable() ? dsaMuon.outerPhi() : -999);

    dzPV.push_back(dsaMuon.dz(pv.position()));
    dzPVErr.push_back(std::hypot(dsaMuon.dzError(), pv.zError()));
    reco::TransientTrack transientTrack = builder.build(dsaMuon);
    TrajectoryStateClosestToPoint trajectoryPV = transientTrack.trajectoryStateClosestToPoint(primaryVertex);
    dxyPVTraj.push_back(trajectoryPV.perigeeParameters().transverseImpactParameter());
    dxyPVTrajErr.push_back(trajectoryPV.perigeeError().transverseImpactParameterError());
    GlobalVector muonRefTrackDir(dsaMuon.px(), dsaMuon.py(), dsaMuon.pz());
    dxyPVSigned.push_back(IPTools::signedTransverseImpactParameter(transientTrack, muonRefTrackDir, pv).second.value());
    dxyPVSignedErr.push_back(
        IPTools::signedTransverseImpactParameter(transientTrack, muonRefTrackDir, pv).second.error());

    ip3DPVSigned.push_back(IPTools::signedImpactParameter3D(transientTrack, muonRefTrackDir, pv).second.value());
    ip3DPVSignedErr.push_back(IPTools::signedImpactParameter3D(transientTrack, muonRefTrackDir, pv).second.error());

    float passesDisplacedId = 0;
    if (passesDisplacedID(dsaMuon))
      passesDisplacedId = 1;
    displacedId.push_back(passesDisplacedId);

    // Assigning 5 best matches and corresponding muon indices
    std::vector<std::pair<float, float>> muonMatches(5, std::make_pair(-1.0, -1.0));
    std::vector<std::pair<float, float>> muonDTMatches(5, std::make_pair(-1.0, -1.0));
    std::vector<std::pair<float, float>> muonCSCMatches(5, std::make_pair(-1.0, -1.0));
    std::vector<float> nMuonMatches;
    std::vector<float> nMuonDTMatches;
    std::vector<float> nMuonCSCMatches;
    for (unsigned int j = 0; j < nMuons; j++) {
      if (j > 4)
        break;
      const pat::Muon& muon = patMuons[j];
      // Muon-DSA Matches Table
      auto [nDTMatches, nCSCMatches] = getMatches(muon, dsaMuon, minPositionDiffForMatching);
      int nMatches = nDTMatches + nCSCMatches;
      muonMatches[j] = std::make_pair(nMatches, j);
      muonDTMatches[j] = std::make_pair(nDTMatches, j);
      muonCSCMatches[j] = std::make_pair(nCSCMatches, j);
      nMuonMatches.push_back(nMatches);
      nMuonDTMatches.push_back(nDTMatches);
      nMuonCSCMatches.push_back(nCSCMatches);
    }
    nMatchesPerMuon.push_back(nMuonMatches);
    nMatchesPerMuon.push_back(nMuonDTMatches);
    nMatchesPerMuon.push_back(nMuonCSCMatches);
    std::sort(muonMatches.rbegin(), muonMatches.rend());
    std::sort(muonDTMatches.rbegin(), muonDTMatches.rend());
    std::sort(muonCSCMatches.rbegin(), muonCSCMatches.rend());
    muonMatch1.push_back(muonMatches[0].first);
    muonMatch1idx.push_back(muonMatches[0].second);
    muonMatch2.push_back(muonMatches[1].first);
    muonMatch2idx.push_back(muonMatches[1].second);
    muonMatch3.push_back(muonMatches[2].first);
    muonMatch3idx.push_back(muonMatches[2].second);
    muonMatch4.push_back(muonMatches[3].first);
    muonMatch4idx.push_back(muonMatches[3].second);
    muonMatch5.push_back(muonMatches[4].first);
    muonMatch5idx.push_back(muonMatches[4].second);

    muonDTMatch1.push_back(muonDTMatches[0].first);
    muonDTMatch1idx.push_back(muonDTMatches[0].second);
    muonDTMatch2.push_back(muonDTMatches[1].first);
    muonDTMatch2idx.push_back(muonDTMatches[1].second);
    muonDTMatch3.push_back(muonDTMatches[2].first);
    muonDTMatch3idx.push_back(muonDTMatches[2].second);
    muonCSCMatch1.push_back(muonCSCMatches[0].first);
    muonCSCMatch1idx.push_back(muonCSCMatches[0].second);
    muonCSCMatch2.push_back(muonCSCMatches[1].first);
    muonCSCMatch2idx.push_back(muonCSCMatches[1].second);
    muonCSCMatch3.push_back(muonCSCMatches[2].first);
    muonCSCMatch3idx.push_back(muonCSCMatches[2].second);

    auto [nDTSegments_, nCSCSegments_] = getSegments(dsaMuon);
    nSegments.push_back(nDTSegments_ + nCSCSegments_);
    nDTSegments.push_back(nDTSegments_);
    nCSCSegments.push_back(nCSCSegments_);

    // ---- ref_: hits of the track's own extra ----
    if (dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable()) {
      auto segs = sidmnano::segmentsFromHits(dsaMuon);
      refCols.fill(&segs, patMuons, minPositionDiffForMatching, dsaMuon.outerEta(), dsaMuon.outerPhi());
      refOuterPosEta.push_back(dsaMuon.outerPosition().eta());
      refOuterPosPhi.push_back(dsaMuon.outerPosition().phi());
    } else {
      refCols.fill(nullptr, patMuons, minPositionDiffForMatching);
      refOuterPosEta.push_back(-999);
      refOuterPosPhi.push_back(-999);
    }

    // ---- link to the displaced PAT muon ----
    int link = -1, nCand = 0;
    for (unsigned int k = 0; k < dispMuons.size(); k++) {
      reco::TrackRef sa = dispMuons[k].standAloneMuon();
      if (sa.isNonnull() && sameTrack(*sa, dsaMuon)) {
        if (nCand == 0)
          link = k;
        nCand++;
      }
    }
    dispMuIdx.push_back(link);
    dispMuNCand.push_back(nCand);
    dispMuIdxRef.push_back(refLinkAvailable ? dispIdxByRef[i] : -2);

    nDTStations.push_back(dsaMuon.hitPattern().dtStationsWithValidHits());
    nCSCStations.push_back(dsaMuon.hitPattern().cscStationsWithValidHits());

    int cls = 0;
    if (link >= 0) {
      const pat::Muon& dmu = dispMuons[link];
      dispMuType.push_back(dmu.type());
      dispMuPt.push_back(dmu.pt());
      if (dmu.innerTrack().isNonnull()) {
        dispMuTrkPt.push_back(dmu.innerTrack()->pt());
        dispMuTrkEta.push_back(dmu.innerTrack()->eta());
        dispMuTrkPhi.push_back(dmu.innerTrack()->phi());
      } else {
        dispMuTrkPt.push_back(-1);
        dispMuTrkEta.push_back(-999);
        dispMuTrkPhi.push_back(-999);
      }

      // ---- ex_: hits through the PAT muon, only from the stored displaced-muon extras ----
      reco::TrackRef sa = dmu.standAloneMuon();
      bool exOk = sa->extra().isNonnull() && sa->extra().id() == displacedExtrasID && sa->extra().isAvailable();
      if (exOk) {
        auto segs = sidmnano::segmentsFromHits(*sa);
        exCols.fill(&segs, patMuons, minPositionDiffForMatching, sa->outerEta(), sa->outerPhi());
      } else {
        exCols.fill(nullptr, patMuons, minPositionDiffForMatching);
      }
      bool standaloneOnly = dmu.isStandAloneMuon() && !dmu.isGlobalMuon() && !dmu.isTrackerMuon();
      if (standaloneOnly && exOk)
        cls = 1;
      else if (dmu.isGlobalMuon() || (dmu.isTrackerMuon() && dmu.isStandAloneMuon()))
        cls = 2;

      // ---- rb: segments from the segment matches of the PAT muon ----
      auto hitStations = sidmnano::stationsWithValidHits(dsaMuon.hitPattern());
      auto outer = sidmnano::outerPositionFromMatches(dmu, dsaMuon.hitPattern(), geometry);
      const sidmnano::SegmentSelection sels[3] = {sidmnano::SegmentSelection::All,
                                                  sidmnano::SegmentSelection::Arbitrated,
                                                  sidmnano::SegmentSelection::ArbitratedInHitStations};
      for (int v = 0; v < 3; v++) {
        auto segs = sidmnano::segmentsFromMatches(dmu, sels[v], hitStations);
        rbCols[v].fill(&segs, patMuons, minPositionDiffForMatching);
      }
      rbOuterEta.push_back(outer.eta);
      rbOuterPhi.push_back(outer.phi);
      rbOuterSubdet.push_back(outer.subdet);
      rbOuterStation.push_back(outer.station);
    } else {
      dispMuType.push_back(0);
      dispMuPt.push_back(-1);
      dispMuTrkPt.push_back(-1);
      dispMuTrkEta.push_back(-999);
      dispMuTrkPhi.push_back(-999);
      exCols.fill(nullptr, patMuons, minPositionDiffForMatching);
      for (int v = 0; v < 3; v++)
        rbCols[v].fill(nullptr, patMuons, minPositionDiffForMatching);
      rbOuterEta.push_back(-999);
      rbOuterPhi.push_back(-999);
      rbOuterSubdet.push_back(0);
      rbOuterStation.push_back(0);
    }
    dsaClass.push_back(cls);
  }

  auto dsaMuonTab = std::make_unique<nanoaod::FlatTable>(dsaMuons.size(), name_, false, extension_);

  dsaMuonTab->addColumn<float>("idx", idx, "");
  dsaMuonTab->addColumn<float>("trkNumPlanes", trkNumPlanes, "");
  dsaMuonTab->addColumn<float>("trkNumHits", trkNumHits, "");
  dsaMuonTab->addColumn<float>("trkNumDTHits", trkNumDTHits, "");
  dsaMuonTab->addColumn<float>("trkNumCSCHits", trkNumCSCHits, "");

  dsaMuonTab->addColumn<float>("outerEta", outerEta, "");
  dsaMuonTab->addColumn<float>("outerPhi", outerPhi, "");

  dsaMuonTab->addColumn<float>("dzPV", dzPV, "");
  dsaMuonTab->addColumn<float>("dzPVErr", dzPVErr, "");
  dsaMuonTab->addColumn<float>("dxyPVTraj", dxyPVTraj, "");
  dsaMuonTab->addColumn<float>("dxyPVTrajErr", dxyPVTrajErr, "");
  dsaMuonTab->addColumn<float>("dxyPVSigned", dxyPVSigned, "");
  dsaMuonTab->addColumn<float>("dxyPVSignedErr", dxyPVSignedErr, "");
  dsaMuonTab->addColumn<float>("ip3DPVSigned", ip3DPVSigned, "");
  dsaMuonTab->addColumn<float>("ip3DPVSignedErr", ip3DPVSignedErr, "");

  dsaMuonTab->addColumn<float>("displacedID", displacedId, "");

  dsaMuonTab->addColumn<float>("muonMatch1", muonMatch1, "");
  dsaMuonTab->addColumn<float>("muonMatch1idx", muonMatch1idx, "");
  dsaMuonTab->addColumn<float>("muonMatch2", muonMatch2, "");
  dsaMuonTab->addColumn<float>("muonMatch2idx", muonMatch2idx, "");
  dsaMuonTab->addColumn<float>("muonMatch3", muonMatch3, "");
  dsaMuonTab->addColumn<float>("muonMatch3idx", muonMatch3idx, "");
  dsaMuonTab->addColumn<float>("muonMatch4", muonMatch4, "");
  dsaMuonTab->addColumn<float>("muonMatch4idx", muonMatch4idx, "");
  dsaMuonTab->addColumn<float>("muonMatch5", muonMatch5, "");
  dsaMuonTab->addColumn<float>("muonMatch5idx", muonMatch5idx, "");

  dsaMuonTab->addColumn<float>("muonDTMatch1", muonDTMatch1, "");
  dsaMuonTab->addColumn<float>("muonDTMatch1idx", muonDTMatch1idx, "");
  dsaMuonTab->addColumn<float>("muonDTMatch2", muonDTMatch2, "");
  dsaMuonTab->addColumn<float>("muonDTMatch2idx", muonDTMatch2idx, "");
  dsaMuonTab->addColumn<float>("muonDTMatch3", muonDTMatch3, "");
  dsaMuonTab->addColumn<float>("muonDTMatch3idx", muonDTMatch3idx, "");

  dsaMuonTab->addColumn<float>("muonCSCMatch1", muonCSCMatch1, "");
  dsaMuonTab->addColumn<float>("muonCSCMatch1idx", muonCSCMatch1idx, "");
  dsaMuonTab->addColumn<float>("muonCSCMatch2", muonCSCMatch2, "");
  dsaMuonTab->addColumn<float>("muonCSCMatch2idx", muonCSCMatch2idx, "");
  dsaMuonTab->addColumn<float>("muonCSCMatch3", muonCSCMatch3, "");
  dsaMuonTab->addColumn<float>("muonCSCMatch3idx", muonCSCMatch3idx, "");

  dsaMuonTab->addColumn<float>("nSegments", nSegments, "");
  dsaMuonTab->addColumn<float>("nDTSegments", nDTSegments, "");
  dsaMuonTab->addColumn<float>("nCSCSegments", nCSCSegments, "");

  refCols.addTo(*dsaMuonTab, "ref_", true, "hits of the track's own extra");
  dsaMuonTab->addColumn<float>("ref_outerPosEta", refOuterPosEta, "eta of the outermost hit position (own extra)");
  dsaMuonTab->addColumn<float>("ref_outerPosPhi", refOuterPosPhi, "phi of the outermost hit position (own extra)");
  exCols.addTo(*dsaMuonTab, "ex_", true, "hits through the displaced PAT muon, stored extras only");
  rbCols[0].addTo(*dsaMuonTab, "rb1_", false, "all segment matches of the displaced PAT muon");
  rbCols[1].addTo(*dsaMuonTab, "rb2_", false, "arbitrated segment matches of the displaced PAT muon");
  rbCols[2].addTo(*dsaMuonTab, "rb3_", false, "arbitrated segment matches in stations with valid hits");
  dsaMuonTab->addColumn<float>(
      "rb_outerEta", rbOuterEta, "eta of the propagated track at the matched chamber of the outermost station");
  dsaMuonTab->addColumn<float>(
      "rb_outerPhi", rbOuterPhi, "phi of the propagated track at the matched chamber of the outermost station");
  dsaMuonTab->addColumn<int>("rb_outerSubdet", rbOuterSubdet, "subdetector of that chamber (1 DT, 2 CSC)");
  dsaMuonTab->addColumn<int>("rb_outerStation", rbOuterStation, "station of that chamber");
  dsaMuonTab->addColumn<int>("cls", dsaClass, "1 = S, 2 = T, 0 = N");
  dsaMuonTab->addColumn<int>("dispMuIdx", dispMuIdx, "index of the displaced PAT muon (kinematic link), -1 if none");
  dsaMuonTab->addColumn<int>("dispMuNCand", dispMuNCand, "number of displaced PAT muons with identical kinematics");
  dsaMuonTab->addColumn<int>(
      "dispMuIdxRef", dispMuIdxRef, "index of the displaced PAT muon through references; -1 none, -2 unavailable");
  dsaMuonTab->addColumn<int>("dispMuType", dispMuType, "reco::Muon type bits of the displaced PAT muon");
  dsaMuonTab->addColumn<float>("dispMuPt", dispMuPt, "pt of the displaced PAT muon");
  dsaMuonTab->addColumn<float>("dispMuTrkPt", dispMuTrkPt, "pt of its tracker track, -1 if none");
  dsaMuonTab->addColumn<float>("dispMuTrkEta", dispMuTrkEta, "eta of its tracker track");
  dsaMuonTab->addColumn<float>("dispMuTrkPhi", dispMuTrkPhi, "phi of its tracker track");
  dsaMuonTab->addColumn<int>("nDTStations", nDTStations, "DT stations with valid hits");
  dsaMuonTab->addColumn<int>("nCSCStations", nCSCStations, "CSC stations with valid hits");

  iEvent.put(std::move(dsaMuonTab));
}

bool MiniAODDSAMuonTableProducer::passesDisplacedID(const reco::Track& dsaMuon) const {
  // displaced muon Id as recommended by Muon POG
  float validHits = dsaMuon.hitPattern().numberOfValidMuonCSCHits() + dsaMuon.hitPattern().numberOfValidMuonDTHits();
  if (validHits > 12) {
    if (dsaMuon.hitPattern().numberOfValidMuonCSCHits() != 0 ||
        (dsaMuon.hitPattern().numberOfValidMuonCSCHits() == 0 && dsaMuon.hitPattern().numberOfValidMuonDTHits() > 18)) {
      if (dsaMuon.normalizedChi2() < 2.5) {
        if (dsaMuon.ptError() / dsaMuon.pt() < 1) {
          return true;
        }
      }
    }
  }
  return false;
}

// Returns number of DT and CSC segments of the DSA muon are associated to the PAT muon
std::tuple<int, int> MiniAODDSAMuonTableProducer::getMatches(const pat::Muon& muon,
                                                             const reco::Track& dsaMuon,
                                                             float minPositionDiff) const {
  int nMatchesDT = 0;
  int nMatchesCSC = 0;

  if (dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable()) {
    for (auto& hit : dsaMuon.recHits()) {
      if (!hit->isValid())
        continue;
      DetId id = hit->geographicalId();
      if (id.det() != DetId::Muon)
        continue;

      if (id.subdetId() == MuonSubdetId::DT || id.subdetId() == MuonSubdetId::CSC) {
        for (auto& chamber : muon.matches()) {
          if (chamber.id.rawId() != id.rawId())
            continue;

          for (auto& segment : chamber.segmentMatches) {
            if (fabs(segment.x - hit->localPosition().x()) < minPositionDiff &&
                fabs(segment.y - hit->localPosition().y()) < minPositionDiff) {
              if (id.subdetId() == MuonSubdetId::DT)
                nMatchesDT++;
              else
                nMatchesCSC++;
              break;
            }
          }
        }
      }
    }
  }
  return {nMatchesDT, nMatchesCSC};
}

// central algorithm, kept as is (its CSC count tests the DT sub-detector)
std::tuple<int, int> MiniAODDSAMuonTableProducer::getSegments(const reco::Track& dsaMuon) const {
  int nHitsDT = 0;
  int nHitsCSC = 0;
  if (dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable()) {
    for (auto& hit : dsaMuon.recHits()) {
      if (!hit->isValid())
        continue;
      DetId id = hit->geographicalId();
      if (id.det() != DetId::Muon)
        continue;
      if (id.subdetId() == MuonSubdetId::DT)
        nHitsDT++;
      if (id.subdetId() == MuonSubdetId::DT)
        nHitsCSC++;
    }
  }
  return {nHitsDT, nHitsCSC};
}

#include "FWCore/Framework/interface/MakerMacros.h"
DEFINE_FWK_MODULE(MiniAODDSAMuonTableProducer);
