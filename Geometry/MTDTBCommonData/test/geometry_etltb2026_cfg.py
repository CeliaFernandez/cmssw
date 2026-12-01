import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

# usage: cmsRun geometry_etltb2026_cfg.py tb=SPS|DESY
options = VarParsing.VarParsing()
options.register('tb',
                 'SPS',
                 VarParsing.VarParsing.multiplicity.singleton,
                 VarParsing.VarParsing.varType.string,
                 "ETL test beam setup: SPS (2026) or DESY (2027)")
options.parseArguments()
tbGeometry = {'SPS': 'ETLTB2026', 'DESY': 'ETLTB2027'}
if options.tb not in tbGeometry:
    raise ValueError("tb must be 'SPS' or 'DESY', got '%s'" % options.tb)

from Configuration.ProcessModifiers.dd4hep_cff import dd4hep
from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9

process = cms.Process("GeometryTest", Phase2C22I13M9,dd4hep)

process.source = cms.Source("EmptyIOVSource",
                            lastValue = cms.uint64(1),
                            timetype = cms.string('runnumber'),
                            firstValue = cms.uint64(1),
                            interval = cms.uint64(1)
                            )

process.maxEvents = cms.untracked.PSet(
    input = cms.untracked.int32(1)
)

process.load("FWCore.MessageLogger.MessageLogger_cfi")
process.MessageLogger.cerr.threshold = cms.untracked.string('INFO')
process.MessageLogger.cerr.INFO = cms.untracked.PSet(
    limit = cms.untracked.int32(0)
)
process.MessageLogger.cerr.MTDDigiGeometryAnalyzer = cms.untracked.PSet(
    limit = cms.untracked.int32(0)
)
process.MessageLogger.cerr.DD4hep_TestPixelTopology = cms.untracked.PSet(
    limit = cms.untracked.int32(0)
)
process.MessageLogger.cerr.MTDUnitTest = cms.untracked.PSet(
    limit = cms.untracked.int32(0)
)
process.MessageLogger.files.mtdGeometryDD4hep = cms.untracked.PSet(
    DEBUG = cms.untracked.PSet(
        limit = cms.untracked.int32(0)
    ),
    ERROR = cms.untracked.PSet(
        limit = cms.untracked.int32(0)
    ),
    FWKINFO = cms.untracked.PSet(
        limit = cms.untracked.int32(0)
    ),
    INFO = cms.untracked.PSet(
        limit = cms.untracked.int32(0)
    ),
    MTDUnitTest = cms.untracked.PSet(
        limit = cms.untracked.int32(-1)
    ),
    WARNING = cms.untracked.PSet(
        limit = cms.untracked.int32(0)
    ),
    noLineBreaks = cms.untracked.bool(True),
    threshold = cms.untracked.string('INFO')
)

process.load('Geometry.MTDTBCommonData.GeometryDD4hepExtended%sReco_%s_cff' % (tbGeometry[options.tb], options.tb))

process.Timing = cms.Service("Timing")

process.prod = cms.EDAnalyzer("MTDDigiGeometryAnalyzer")
process.prod2 = cms.EDAnalyzer("DD4hep_TestPixelTopology",
    DDDetector = cms.ESInputTag('',''),
    ddTopNodeName = cms.untracked.string('EndcapTimingLayer')
)

# MTDDigiGeometryAnalyzer (prod) assumes BTL is present (pDD->detsBTL().front()), not run here
process.p1 = cms.Path(process.prod2)
