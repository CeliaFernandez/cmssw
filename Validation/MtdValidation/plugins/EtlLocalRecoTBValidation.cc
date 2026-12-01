// -*- C++ -*-
//
// Package:    Validation/MtdValidation
// Class:      EtlLocalRecoTBValidation
//
/**\class EtlLocalRecoTBValidation EtlLocalRecoTBValidation.cc Validation/MtdValidation/plugins/EtlLocalRecoTBValidation.cc

 Description: ETL RECO hits and clusters validation

 Implementation:
     [Notes on implementation]
*/

#include <string>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"

#include "DQMServices/Core/interface/DQMEDAnalyzer.h"
#include "DQMServices/Core/interface/DQMStore.h"

#include "DataFormats/Common/interface/ValidHandle.h"
#include "DataFormats/Math/interface/GeantUnits.h"
#include "DataFormats/ForwardDetId/interface/ETLDetId.h"
#include "DataFormats/FTLRecHitSoA/interface/ETLBaseRecHitHostCollection.h"
#include "DataFormats/FTLRecHitSoA/interface/ETLRecHitHostCollection.h"
#include "DataFormats/TrackerRecHit2D/interface/MTDTrackingRecHit.h"

#include "SimDataFormats/CrossingFrame/interface/CrossingFrame.h"
#include "SimDataFormats/CrossingFrame/interface/MixCollection.h"
#include "SimDataFormats/TrackingHit/interface/PSimHit.h"

#include "SimFastTiming/FastTimingCommon/interface/MTDDigitizerTypes.h"

#include "Geometry/Records/interface/MTDDigiGeometryRecord.h"
#include "Geometry/Records/interface/MTDTopologyRcd.h"
#include "Geometry/MTDGeometryBuilder/interface/MTDGeometry.h"
#include "Geometry/MTDGeometryBuilder/interface/ProxyMTDTopology.h"
#include "Geometry/MTDGeometryBuilder/interface/RectangularMTDTopology.h"
#include "Geometry/MTDGeometryBuilder/interface/MTDTopology.h"
#include "Geometry/MTDCommonData/interface/MTDTopologyMode.h"
#include "Geometry/MTDGeometryBuilder/interface/MTDGeomUtil.h"

#include "RecoLocalFastTime/Records/interface/MTDCPERecord.h"

#include "MTDHit.h"

class EtlLocalRecoTBValidation : public DQMEDAnalyzer {
public:
  explicit EtlLocalRecoTBValidation(const edm::ParameterSet&);
  ~EtlLocalRecoTBValidation() override;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void bookHistograms(DQMStore::IBooker&, edm::Run const&, edm::EventSetup const&) override;

  void analyze(const edm::Event&, const edm::EventSetup&) override;

  // ------------ member data ------------

  const std::string folder_;
  const float hitMinEnergy2Dis_;
  const bool baseRecHitsPlots_;
  const double hitMinAmplitude_;

  const int layer0Disk_;
  const int layer0DiskSide_;
  const int layer1Disk_;
  const int layer1DiskSide_;
  const int layer2Disk_;
  const int layer2DiskSide_;

  edm::EDGetTokenT<etlrechit::ETLBaseRecHitHostCollection> etlBaseRecHitsSoAToken_;
  edm::EDGetTokenT<etlrechit::ETLRecHitHostCollection> etlRecHitsSoAToken_;
  edm::EDGetTokenT<CrossingFrame<PSimHit>> etlSimHitsToken_;
  edm::EDGetTokenT<MTDTrackingDetSetVector> mtdTrackingHitToken_;

  const edm::ESGetToken<MTDGeometry, MTDDigiGeometryRecord> mtdgeoToken_;
  const edm::ESGetToken<MTDTopology, MTDTopologyRcd> mtdtopoToken_;

  // --- histograms declaration

  MonitorElement* meNhits_[3];
  MonitorElement* meHitTime_[3];
  MonitorElement* meHitTimeError_[3];
  MonitorElement* meHitToT_[3];

  MonitorElement* meZOccupancy_[3];
  MonitorElement* meHitMap_[3];
  MonitorElement* meLocalOccupancy_[3];
  MonitorElement* meHitXlocal_[3];
  MonitorElement* meHitYlocal_[3];

  MonitorElement* meDeltaT_[3];
  MonitorElement* meToAvsToA_[3];  // pairs: 0-1, 1-2, 2-0
  MonitorElement* meToTvsToT_[3];

  MonitorElement* meTimeRes_;
  MonitorElement* meTPullvsE_;
  MonitorElement* meTPullvsEta_;

  // --- UncalibratedRecHits histograms

  static constexpr int nBinsTot_ = 20;
  static constexpr float binWidthTot_ = 1.3;  // in MIP units

  MonitorElement* meTimeResTot_[2][nBinsTot_];

  static constexpr int nBinsEta_ = 26;
  static constexpr float binWidthEta_ = 0.05;
  static constexpr float etaMin_ = 1.65;

  MonitorElement* meTimeResEta_[2][nBinsEta_];
};

// ------------ constructor and destructor --------------
EtlLocalRecoTBValidation::EtlLocalRecoTBValidation(const edm::ParameterSet& iConfig)
    : folder_(iConfig.getParameter<std::string>("folder")),
      hitMinEnergy2Dis_(iConfig.getParameter<double>("hitMinimumEnergy2Dis")),
      baseRecHitsPlots_(iConfig.getParameter<bool>("BaseRecHitsPlots")),
      hitMinAmplitude_(iConfig.getParameter<double>("HitMinimumAmplitude")),
      layer0Disk_(iConfig.getParameter<int>("layer0Disk")),
      layer0DiskSide_(iConfig.getParameter<int>("layer0DiskSide")),
      layer1Disk_(iConfig.getParameter<int>("layer1Disk")),
      layer1DiskSide_(iConfig.getParameter<int>("layer1DiskSide")),
      layer2Disk_(iConfig.getParameter<int>("layer2Disk")),
      layer2DiskSide_(iConfig.getParameter<int>("layer2DiskSide")),
      mtdgeoToken_(esConsumes<MTDGeometry, MTDDigiGeometryRecord>()),
      mtdtopoToken_(esConsumes<MTDTopology, MTDTopologyRcd>()) {
  etlRecHitsSoAToken_ =
      consumes<etlrechit::ETLRecHitHostCollection>(iConfig.getParameter<edm::InputTag>("recHitsSoATag"));
  etlBaseRecHitsSoAToken_ =
      consumes<etlrechit::ETLBaseRecHitHostCollection>(iConfig.getParameter<edm::InputTag>("baseRecHitsSoATag"));
  etlSimHitsToken_ = consumes<CrossingFrame<PSimHit>>(iConfig.getParameter<edm::InputTag>("simHitsTag"));
  mtdTrackingHitToken_ = consumes<MTDTrackingDetSetVector>(iConfig.getParameter<edm::InputTag>("trkHitTag"));
}

EtlLocalRecoTBValidation::~EtlLocalRecoTBValidation() {}

// ------------ method called for each event  ------------
void EtlLocalRecoTBValidation::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {
  using namespace edm;
  using namespace std;
  using namespace geant_units::operators;
  using namespace mtd;

  auto geometryHandle = iSetup.getTransientHandle(mtdgeoToken_);
  const MTDGeometry* geom = geometryHandle.product();

  MTDGeomUtil geomUtil;
  geomUtil.setGeometry(geom);

  auto etlRecHitsSoAHandle = makeValid(iEvent.getHandle(etlRecHitsSoAToken_));
  auto etlSimHitsHandle = makeValid(iEvent.getHandle(etlSimHitsToken_));
  MixCollection<PSimHit> etlSimHits(etlSimHitsHandle.product());

#ifdef EDM_ML_DEBUG
  auto mtdTrkHitHandle = makeValid(iEvent.getHandle(mtdTrackingHitToken_));
  for (const auto& hits : *mtdTrkHitHandle) {
    if (MTDDetId(hits.id()).mtdSubDetector() == MTDDetId::MTDType::ETL) {
      LogDebug("EtlLocalRecoValidation") << "MTD cluster DetId " << hits.id() << " # cluster " << hits.size();
      for (const auto& hit : hits) {
        LogDebug("EtlLocalRecoValidation")
            << "MTD_TRH: " << hit.localPosition().x() << "," << hit.localPosition().y() << " : "
            << hit.localPositionError().xx() << "," << hit.localPositionError().yy() << " : " << hit.time() << " : "
            << hit.timeError();
      }
    }
  }
#endif

  // --- Loop over the ETL SIM hits
  std::unordered_map<mtd_digitizer::MTDCellId, MTDHit> m_etlSimHits[4];
  for (auto const& simHit : etlSimHits) {
    // --- Use only hits compatible with the in-time bunch-crossing
    if (simHit.tof() < 0 || simHit.tof() > 25.)
      continue;

    ETLDetId id = simHit.detUnitId();

    int idet = -1;
    int ietroc = 2 * (id.modType() - 1) + (id.sensor() - 1);

    if ( (id.zside() == 1) && (id.nDisc() == layer0Disk_) && (id.discSide() == layer0DiskSide_) ) {
      idet = 0;
    } else if ( (id.zside() == 1) && (id.nDisc() == layer1Disk_) && (id.discSide() == layer1DiskSide_) ) {
      idet = 1;
    } else if ( (id.zside() == 1) && (id.nDisc() == layer2Disk_) && (id.discSide() == layer2DiskSide_) ) {
      idet = 2;
    } else {
      //edm::LogWarning("EtlLocalRecoTBValidation") << "Unknown ETL DetId configuration for test beam setup: " << id;
      continue;
    }

    const auto& position = simHit.localPosition();

    LocalPoint simscaled(convertMmToCm(position.x()), convertMmToCm(position.y()), convertMmToCm(position.z()));
    std::pair<uint8_t, uint8_t> pixel = geomUtil.pixelInModule(id, simscaled);

    mtd_digitizer::MTDCellId pixelId(id.rawId(), pixel.first, pixel.second);
    auto simHitIt = m_etlSimHits[idet].emplace(pixelId, MTDHit()).first;

    // --- Accumulate the energy (in MeV) of SIM hits in the same detector cell
    (simHitIt->second).energy += convertUnitsTo(0.001_MeV, simHit.energyLoss());

    // --- Get the time of the first SIM hit in the cell
    if ((simHitIt->second).time == 0 || simHit.tof() < (simHitIt->second).time) {
      (simHitIt->second).time = simHit.tof();

      auto hit_pos = simHit.localPosition();
      (simHitIt->second).x = hit_pos.x();
      (simHitIt->second).y = hit_pos.y();
      (simHitIt->second).z = hit_pos.z();

      (simHitIt->second).thetaAtEntry = simHit.thetaAtEntry();
    }

  }  // simHit loop

  // --- Loop over the ELT RECO hits
  unsigned int n_reco_etl[3] = {0, 0, 0};
  std::vector<etlrechit::ETLRecHitSoA::ConstView::const_element> recHitsPerLayer[3];
  for (int i = 0; i < etlRecHitsSoAHandle->view().metadata().size(); i++) {
    auto recHit = etlRecHitsSoAHandle->view()[i];
    LogTrace("EtlLocalRecoTBValidation")
        << "@RH detid " << recHit.rawDetId() << " r/c " << recHit.row() << "/" << recHit.column() << " ToA,dToA,ToT "
        << recHit.toa() << ", " << recHit.toa_error() << ", " << recHit.tot();
    double weight = 1.0;
    ETLDetId detId = recHit.rawDetId();
    DetId geoId = detId.geographicalId();
    const MTDGeomDet* thedet = geom->idToDet(geoId);
    if (thedet == nullptr)
      throw cms::Exception("EtlLocalRecoTBValidation") << "GeographicalID: " << std::hex << geoId.rawId() << " ("
                                                        << detId.rawId() << ") is invalid!" << std::dec << std::endl;
    const ProxyMTDTopology& topoproxy = static_cast<const ProxyMTDTopology&>(thedet->topology());
    const RectangularMTDTopology& topo = static_cast<const RectangularMTDTopology&>(topoproxy.specificTopology());

    Local3DPoint local_point(topo.localX(recHit.row()), topo.localY(recHit.column()), 0.);
    const auto& global_point = thedet->toGlobal(local_point);

    int idet = 999;

    int ietroc = 2 * (detId.modType() - 1) + (detId.sensor() - 1);

    if ( (detId.zside() == 1) && (detId.nDisc() == layer0Disk_) && (detId.discSide() == layer0DiskSide_) ) {
      idet = 0;
    } else if ( (detId.zside() == 1) && (detId.nDisc() == layer1Disk_) && (detId.discSide() == layer1DiskSide_) ) {
      idet = 1;
    } else if ( (detId.zside() == 1) && (detId.nDisc() == layer2Disk_) && (detId.discSide() == layer2DiskSide_) ) {
      idet = 2;
    } else {
      //edm::LogWarning("EtlLocalRecoTBValidation") << "Unknown ETL DetId configuration for test beam setup: " << detId;
      continue;
    }

    // ---  "global" coordinates in a given module
    
    int global_row = -1;
    int global_column = -1;
    if (ietroc == 0) {
      global_row = recHit.row();
      global_column = recHit.column();
    } else if (ietroc == 1) {
      global_row = 31 - recHit.row();
      global_column = 15 - recHit.column();
    } else if (ietroc == 2) {
      global_row = recHit.row();
      global_column = 16 + recHit.column();
    } else if (ietroc == 3) {
      global_row = 31 - recHit.row();
      global_column = 31 - recHit.column();
    }

    // --- Fill the histograms

    meHitTime_[idet]->Fill(recHit.toa());
    meHitTimeError_[idet]->Fill(recHit.toa_error());
    meHitToT_[idet]->Fill(recHit.tot());

    meZOccupancy_[idet]->Fill(global_point.z());
    meLocalOccupancy_[idet]->Fill(local_point.x(), local_point.y());

    meHitMap_[idet]->Fill(global_row, global_column);

    // Resolution histograms
    std::pair<uint8_t, uint8_t> pixel = geomUtil.pixelInModule(detId, local_point);
    mtd_digitizer::MTDCellId pixelId(detId.rawId(), pixel.first, pixel.second);

    if (m_etlSimHits[idet].count(pixelId) == 1) {
      if (m_etlSimHits[idet][pixelId].energy > hitMinEnergy2Dis_) {
        float time_res = recHit.toa() - m_etlSimHits[idet][pixelId].time;

        meTimeRes_->Fill(time_res);

        meTPullvsEta_->Fill(std::abs(global_point.eta()), time_res / recHit.toa_error());
        meTPullvsE_->Fill(m_etlSimHits[idet][pixelId].energy, time_res / recHit.toa_error());
      }
    }

    recHitsPerLayer[idet].push_back(recHit);
    n_reco_etl[idet]++;
  }  // recHit loop

  for (int i = 0; i < 3; i++) {
    meNhits_[i]->Fill(std::log10(n_reco_etl[i]));
  }

  // --- Dummy analysis
  bool tripletExists = (n_reco_etl[0] == 1 && n_reco_etl[1] == 1 && n_reco_etl[2] == 1);
  std::vector<etlrechit::ETLRecHitSoA::ConstView::const_element> triplet;

  if (tripletExists) {
    for (int idet = 0; idet < 3; idet++) {
        triplet.push_back(recHitsPerLayer[idet].back());
    }

    for (int ip = 0; ip < 3; ip++) {
      int ia = ip, ib = (ip + 1) % 3;  // 0-1, 1-2, 2-0
      meDeltaT_[ip]->Fill(triplet[ia].toa() - triplet[ib].toa());
      meToAvsToA_[ip]->Fill(triplet[ia].toa(), triplet[ib].toa());
      meToTvsToT_[ip]->Fill(triplet[ia].tot(), triplet[ib].tot());
    }
  }
}

// ------------ method for histogram booking ------------
void EtlLocalRecoTBValidation::bookHistograms(DQMStore::IBooker& ibook,
                                               edm::Run const& run,
                                               edm::EventSetup const& iSetup) {
  ibook.setCurrentFolder(folder_);

  // --- histograms booking

  meNhits_[0] = ibook.book1D(
      "EtlNhitsLayer0", "Number of ETL RECO hits (Layer 0);log_10(N_{RECO})", 100, 0., 5.25);
  meNhits_[1] = ibook.book1D(
      "EtlNhitsLayer1", "Number of ETL RECO hits (Layer 1);log_10(N_{RECO})", 100, 0., 5.25);
  meNhits_[2] = ibook.book1D(
      "EtlNhitsLayer2", "Number of ETL RECO hits (Layer 2);log_10(N_{RECO})", 100, 0., 5.25);
  meHitTime_[0] = ibook.book1D(
      "EtlHitTimeLayer0", "ETL RECO hits ToA (Layer 0);ToA_{RECO} [ns]", 100, 0., 25.);
  meHitTime_[1] = ibook.book1D(
      "EtlHitTimeLayer1", "ETL RECO hits ToA (Layer 1);ToA_{RECO} [ns]", 100, 0., 25.);
  meHitTime_[2] = ibook.book1D(
      "EtlHitTimeLayer2", "ETL RECO hits ToA (Layer 2);ToA_{RECO} [ns]", 100, 0., 25.);
  meHitToT_[0] = ibook.book1D(
        "EtlHitToTLayer0", "ETL RECO hits ToA (Layer 0);ToT_{RECO} [ns]", 100, 0., 25.);    
  meHitToT_[1] = ibook.book1D(
        "EtlHitToTLayer1", "ETL RECO hits ToA (Layer 1);ToT_{RECO} [ns]", 100, 0., 25.);    
  meHitToT_[2] = ibook.book1D(
        "EtlHitToTLayer2", "ETL RECO hits ToA (Layer 2);ToT_{RECO} [ns]", 100, 0., 25.);    
  meHitTimeError_[0] =
      ibook.book1D("EtlHitTimeErrorLayer0",
                   "ETL RECO hits ToA error (Layer 0);#sigma^{ToA}_{RECO} [ns]",
                   50,
                   0.,
                   0.1);
  meHitTimeError_[1] = ibook.book1D(
      "EtlHitTimeErrorLayer1", "ETL RECO hits ToA error (Layer 1);#sigma^{ToA}_{RECO} [ns]", 50, 0., 0.1);
  meHitTimeError_[2] =
      ibook.book1D("EtlHitTimeErrorLayer2",
                   "ETL RECO hits ToA error (Layer 2);#sigma^{ToA}_{RECO} [ns]",
                   50,
                   0.,
                   0.1);
  meHitMap_[0] = ibook.book2D(
    "EtlHitMapLayer0", "ETL RECO hit map (Layer 0);Column; Row;", 32, 0., 32., 32, 0., 32.);    
  meHitMap_[1] = ibook.book2D(
    "EtlHitMapLayer1", "ETL RECO hit map (Layer 1);Column; Row;", 32, 0., 32., 32, 0., 32.);    
  meHitMap_[2] = ibook.book2D(
    "EtlHitMapLayer2", "ETL RECO hit map (Layer 2);Column; Row;", 32, 0., 32., 32, 0., 32.);    

  {
    meZOccupancy_[0] =
        ibook.book1D("EtlOccupancyZLayer0",
                     "ETL RECO hits occupancy (Layer 0);Z_{RECO} [cm];", 135, 0., 50.);
    meZOccupancy_[1] =
        ibook.book1D("EtlOccupancyZLayer1",
                     "ETL RECO hits occupancy (Layer 1);Z_{RECO} [cm];", 135, 0., 50.);
    meZOccupancy_[2] =
        ibook.book1D("EtlOccupancyZLayer2",
                     "ETL RECO hits occupancy (Layer 2);Z_{RECO} [cm];", 135, 0., 50.);
             
    meLocalOccupancy_[0] = ibook.book2D("EtlLocalOccupancyLayer0",
                                        "ETL RECO hits local occupancy (Layer 0);X_{RECO} [cm];Y_{RECO} [cm]",
                                        100,
                                        -2.2,
                                        2.2,
                                        50,
                                        -1.1,
                                        1.1);
    meLocalOccupancy_[1] = ibook.book2D("EtlLocalOccupancyLayer1",
                                        "ETL RECO hits local occupancy (Layer 1);X_{RECO} [cm];Y_{RECO} [cm]",
                                        100,
                                        -2.2,
                                        2.2,
                                        50,
                                        -1.1,
                                        1.1);
    meLocalOccupancy_[2] = ibook.book2D("EtlLocalOccupancyLayer2",
      "ETL RECO hits local occupancy (Layer 1);X_{RECO} [cm];Y_{RECO} [cm]",
      100,
      -2.2,
      2.2,
      50,
      -1.1,
      1.1);
  
  }
  meHitXlocal_[0] = ibook.book1D("EtlHitXlocalZneg", "ETL RECO local X (-Z);X_{RECO}^{LOC} [cm]", 100, -2.2, 2.2);
  meHitXlocal_[1] = ibook.book1D("EtlHitXlocalZpos", "ETL RECO local X (+Z);X_{RECO}^{LOC} [cm]", 100, -2.2, 2.2);
  meHitYlocal_[0] = ibook.book1D("EtlHitYlocalZneg", "ETL RECO local Y (-Z);Y_{RECO}^{LOC} [cm]", 50, -1.1, 1.1);
  meHitYlocal_[1] = ibook.book1D("EtlHitYlocalZpos", "ETL RECO local Y (-Z);Y_{RECO}^{LOC} [cm]", 50, -1.1, 1.1);

  meTimeRes_ = ibook.book1D("EtlTimeRes", "ETL time resolution;T_{RECO}-T_{SIM}", 100, -0.5, 0.5);
  meTPullvsE_ = ibook.bookProfile(
      "EtlTPullvsE", "ETL time pull vs E;E_{SIM} [MeV];(T_{RECO}-T_{SIM})/#sigma_{T_{RECO}}", 20, 0., 2., -5., 5., "S");
  meTPullvsEta_ = ibook.bookProfile("EtlTPullvsEta",
                                    "ETL time pull vs #eta;|#eta_{RECO}|;(T_{RECO}-T_{SIM})/#sigma_{T_{RECO}}",
                                    26,
                                    1.65,
                                    3.0,
                                    -5.,
                                    5.,
                                    "S");

  meDeltaT_[0] = ibook.book1D(
    "EtlDeltaTLayer01", "ETL RECO hits delta-ToA (Layer 0 - Layer 1); #Delta ToA_{RECO} [ns]", 100, -10., 10.);
  meDeltaT_[1] = ibook.book1D(
    "EtlDeltaTLayer12", "ETL RECO hits delta-ToA (Layer 1 - Layer 2); #Delta ToA_{RECO} [ns]", 100, -10., 10.);
  meDeltaT_[2] = ibook.book1D(
    "EtlDeltaTLayer20", "ETL RECO hits delta-ToA (Layer 2 - Layer 0); #Delta ToA_{RECO} [ns]", 100, -10., 10.);

  for (int ip = 0; ip < 3; ip++) {
    int ia = ip, ib = (ip + 1) % 3;  // 0-1, 1-2, 2-0
    meToAvsToA_[ip] = ibook.book2D(Form("EtlToALayer%dvsLayer%d", ia, ib),
                                   Form("ETL RECO hits ToA (Layer %d vs Layer %d);ToA_{RECO} Layer %d [ns];ToA_{RECO} Layer %d [ns]", ia, ib, ia, ib),
                                   100, 0., 25., 100, 0., 25.);
    meToTvsToT_[ip] = ibook.book2D(Form("EtlToTLayer%dvsLayer%d", ia, ib),
                                   Form("ETL RECO hits ToT (Layer %d vs Layer %d);ToT_{RECO} Layer %d [ns];ToT_{RECO} Layer %d [ns]", ia, ib, ia, ib),
                                   100, 0., 25., 100, 0., 25.);
  }
                                      

  // --- BaseRecHits histograms

  if (baseRecHitsPlots_) {
    const std::string det_name[2] = {"ETL-", "ETL+"};
    for (unsigned int iside = 0; iside < 2; ++iside) {
      for (unsigned int ihistoTot = 0; ihistoTot < nBinsTot_; ++ihistoTot) {
        std::string hname = Form("TimeResTot_%d_%d", iside, ihistoTot);
        std::string htitle =
            Form("%s time resolution (Tot bin = %d);T_{RECO} - T_{SIM} [ns]", det_name[iside].data(), ihistoTot);
        meTimeResTot_[iside][ihistoTot] = ibook.book1D(hname, htitle, 200, -0.5, 0.5);

      }  // ihistoTot loop

      for (unsigned int ihistoEta = 0; ihistoEta < nBinsEta_; ++ihistoEta) {
        std::string hname = Form("TimeResEta_%d_%d", iside, ihistoEta);
        std::string htitle =
            Form("%s time resolution (|#eta| bin = %d);T_{RECO} - T_{SIM} [ns]", det_name[iside].data(), ihistoEta);
        meTimeResEta_[iside][ihistoEta] = ibook.book1D(hname, htitle, 200, -0.5, 0.5);

      }  // ihistoEta loop
    }
  }
}

// ------------ method fills 'descriptions' with the allowed parameters for the module  ------------
void EtlLocalRecoTBValidation::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;

  desc.add<std::string>("folder", "MTD/ETL/LocalRecoTB");
  desc.add<edm::InputTag>("recHitsSoATag", edm::InputTag("etlRecHitsSoA"));
  desc.add<edm::InputTag>("baseRecHitsSoATag", edm::InputTag("etlBaseRecHitsSoA"));
  desc.add<edm::InputTag>("simHitsTag", edm::InputTag("mix", "g4SimHitsFastTimerHitsEndcap"));
  desc.add<edm::InputTag>("trkHitTag", edm::InputTag("mtdTrackingRecHits"));
  desc.add<double>("hitMinimumEnergy2Dis", 0.001);  // [MeV]
  desc.add<int>("layer0Disk", 1);
  desc.add<int>("layer0DiskSide", 0);
  desc.add<int>("layer1Disk", 1);
  desc.add<int>("layer1DiskSide", 1);
  desc.add<int>("layer2Disk", 2);
  desc.add<int>("layer2DiskSide", 0);
  desc.add<bool>("BaseRecHitsPlots", false);
  desc.add<double>("HitMinimumAmplitude", 0.33);  // [MIP] old, now amplitude for recHit is time_over_threshold in ETL

  descriptions.add("etlLocalRecoTBValid", desc);
}

DEFINE_FWK_MODULE(EtlLocalRecoTBValidation);
