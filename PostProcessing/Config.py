syst_input = {
    "Nominal": {
        "Iter": 1,
        "isCor": False,
    },
    "PDF_Hessian": {
        "Iter": 100,
        "isCor": True,
        "method": "EnsembleAdd",
        "pretty": "PDF replica"
    },
    "PDF_alphaS": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "#alpha_{S} variation"
    },
    "PDF_scale": {
        "Iter": 6,
        "isCor": True,
        "method": "Max",
        "pretty": "Scale variation"
    },
    # "Norm_uncorrelated": {
    #     "Iter": 2,
    #     "isCor": False,
    #     "method": "Max",
    #     "pretty": "Uncorrelated"
    # },
    # "Norm_correlated_161718": {
    #     "Iter": 2,
    #     "isCor": True,
    #     "method": "Max",
    #     "pretty": "Correlated (16, 17, 18)"
    # },
    # "Norm_correlated_1718": {
    #     "Iter": 2,
    #     "isCor": True,
    #     "method": "Max",
    #     "pretty": "Correlated (17, 18)"
    # },
    "MuonEffReco_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Stat. uncertainty"
    },
    "MuonEffReco_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffReco_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Mass Range variation"
    },
    "MuonEffId_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Stat. variation"
    },
    "MuonEffId_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffId_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Mass Range variation"
    },
    "MuonEffIso_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Stat. variation"
    },
    "MuonEffIso_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffIso_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Mass Range variation"
    },
    "MuonEffTrigData_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Data Stat. variation"
    },
    "MuonEffTrigData_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Data Tag Muon Iso. variation"
    },
    "MuonEffTrigData_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Data Mass Range variation"
    },
    "MuonEffTrigMC_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "MC Stat. variation"
    },
    "MuonEffTrigMC_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "MC Tag Muon Iso. variation"
    },
    "MuonEffTrigMC_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "MC Mass Range variation"
    },
    "PileUpReweighting": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "Pile Up Reweighting"
    },
    "JetPuID": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "Jet PU ID"
    },
    "BTagging_bc_correlated": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "b-tag: b,c corr"
    },
    "BTagging_light_correlated": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "b-tag: light corr"
    },
    "BTagging_bc_uncorrelated": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "b-tag: b,c uncorr"
    },
    "BTagging_light_uncorrelated": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "b-tag: light uncorr"
    },
    "L1Prefiring": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "L1 Prefiring"
    },
    "MuonSmearing": {
        "Iter": 1,
        "isCor": True,
        "method": "diff",
        "pretty": "Muon p_{T} Smearing"
    },
    "MuonScaling": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Muon p_{T} Scaling"
    },
    "JetEnergySmearing": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "Jet Energy Smearing"
    },
    "JetEnergyScale_FlavorQCD": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: Flavor QCD, corr"
    },
    "JetEnergyScale_RelativeBal": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: Relative Balance, corr"
    },
    "JetEnergyScale_HF": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: HF, corr"
    },
    "JetEnergyScale_BBEC1": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: BBEC1, corr"
    },
    "JetEnergyScale_EC2": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: EC2, corr"
    },
    "JetEnergyScale_Absolute": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: Absolute, corr"
    },
    "JetEnergyScale_RelativeSample_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: Relative Sample, uncorr"
    },
    "JetEnergyScale_HF_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: HF, uncorr"
    },
    "JetEnergyScale_BBEC1_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: BBEC1, uncorr"
    },
    "JetEnergyScale_EC2_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: EC2, uncorr"
    },
    "JetEnergyScale_Absolute_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: Absolute, uncorr"
    },
}

syst_input_for_merger = {
    "Nominal": {
        "Iter": 1,
        "isCor": False,
    },
    "PDF_Hessian": {
        "Iter": 100,
        "isCor": True,
        "method": "EnsembleAdd",
        "pretty": "PDF replica"
    },
    "PDF_alphaS": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "#alpha_{S} variation"
    },
    "PDF_scale": {
        "Iter": 6,
        "isCor": True,
        "method": "Max",
        "pretty": "Scale variation"
    },
    # "Norm_uncorrelated": {
    #     "Iter": 2,
    #     "isCor": False,
    #     "method": "Max",
    #     "pretty": "Uncorrelated"
    # },
    "Norm_correlated_161718": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "Correlated (16, 17, 18)"
    },
    "Norm_correlated_1718": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "Correlated (17, 18)"
    },
    "MuonEffReco_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Stat. uncertainty"
    },
    "MuonEffReco_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffReco_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Mass Range variation"
    },
    "MuonEffId_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Stat. variation"
    },
    "MuonEffId_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffId_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Mass Range variation"
    },
    "MuonEffIso_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Stat. variation"
    },
    "MuonEffIso_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffIso_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Mass Range variation"
    },
    "MuonEffTrigData_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "Data Stat. variation"
    },
    "MuonEffTrigData_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Data Tag Muon Iso. variation"
    },
    "MuonEffTrigData_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Data Mass Range variation"
    },
    "MuonEffTrigMC_stat": {
        "Iter": 100,
        "isCor": False,
        "method": "Ensemble",
        "pretty": "MC Stat. variation"
    },
    "MuonEffTrigMC_tagIso": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "MC Tag Muon Iso. variation"
    },
    "MuonEffTrigMC_massRange": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "MC Mass Range variation"
    },
    "PileUpReweighting": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "Pile Up Reweighting"
    },
    "JetPuID": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "Jet PU ID"
    },
    "BTagging_bc_correlated": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "b-tag: b,c corr"
    },
    "BTagging_light_correlated": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "b-tag: light corr"
    },
    "BTagging_bc_uncorrelated": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "b-tag: b,c uncorr"
    },
    "BTagging_light_uncorrelated": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "b-tag: light uncorr"
    },
    "L1Prefiring": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "L1 Prefiring"
    },
    "MuonSmearing": {
        "Iter": 1,
        "isCor": True,
        "method": "diff",
        "pretty": "Muon p_{T} Smearing"
    },
    "MuonScaling": {
        "Iter": 100,
        "isCor": True,
        "method": "Ensemble",
        "pretty": "Muon p_{T} Scaling"
    },
    "JetEnergySmearing": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "Jet Energy Smearing"
    },
    "JetEnergyScale_FlavorQCD": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: Flavor QCD, corr"
    },
    "JetEnergyScale_RelativeBal": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: Relative Balance, corr"
    },
    "JetEnergyScale_HF": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: HF, corr"
    },
    "JetEnergyScale_BBEC1": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: BBEC1, corr"
    },
    "JetEnergyScale_EC2": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: EC2, corr"
    },
    "JetEnergyScale_Absolute": {
        "Iter": 2,
        "isCor": True,
        "method": "Max",
        "pretty": "JEC: Absolute, corr"
    },
    "JetEnergyScale_RelativeSample_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: Relative Sample, uncorr"
    },
    "JetEnergyScale_HF_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: HF, uncorr"
    },
    "JetEnergyScale_BBEC1_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: BBEC1, uncorr"
    },
    "JetEnergyScale_EC2_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: EC2, uncorr"
    },
    "JetEnergyScale_Absolute_Uncor": {
        "Iter": 2,
        "isCor": False,
        "method": "Max",
        "pretty": "JEC: Absolute, uncorr"
    },
}

syst_pretty = {
    "PDF_Hessian": {
        "pretty": "PDF replica"
    },
    "PDF_alphaS": {
        "pretty": "#alpha_{S} variation"
    },
    "PDF_scale": {
        "pretty": "Scale variation"
    },
    "Norm_uncorrelated": {
        "pretty": "Uncorrelated"
    },
    "Norm_correlated_161718": {
        "pretty": "Correlated (16, 17, 18)"
    },
    "Norm_correlated_1718": {
        "pretty": "Correlated (17, 18)"
    },
    "MuonEffReco": {
        "pretty": "Muon Eff. (Reco)"
    },
    "MuonEffId": {
        "pretty": "Muon Eff. (ID)"
    },
    "MuonEffIso": {
        "pretty": "Muon Eff. (Iso)"
    },
    "MuonEffTrig": {
        "pretty": "Muon Eff. (Trig)"
    },
    "MuonEffReco_stat": {
        "pretty": "Stat. uncertainty"
    },
    "MuonEffReco_tagIso": {
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffReco_massRange": {
        "pretty": "Mass Range variation"
    },
    "MuonEffId_stat": {
        "pretty": "Stat. variation"
    },
    "MuonEffId_tagIso": {
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffId_massRange": {
        "pretty": "Mass Range variation"
    },
    "MuonEffIso_stat": {
        "pretty": "Stat. variation"
    },
    "MuonEffIso_tagIso": {
        "pretty": "Tag Muon Iso. variation"
    },
    "MuonEffIso_massRange": {
        "pretty": "Mass Range variation"
    },
    "MuonEffTrigData_stat": {
        "pretty": "Data Stat. variation"
    },
    "MuonEffTrigData_tagIso": {
        "pretty": "Data Tag Muon Iso. variation"
    },
    "MuonEffTrigData_massRange": {
        "pretty": "Data Mass Range variation"
    },
    "MuonEffTrigMC_stat": {
        "pretty": "MC Stat. variation"
    },
    "MuonEffTrigMC_tagIso": {
        "pretty": "MC Tag Muon Iso. variation"
    },
    "MuonEffTrigMC_massRange": {
        "pretty": "MC Mass Range variation"
    },
    "PileUpReweighting": {
        "pretty": "Pile Up Reweighting"
    },
    "JetPuID": {
        "pretty": "Jet PU ID"
    },
    "BTagging_bc_correlated": {
        "pretty": "b-tag: b,c corr"
    },
    "BTagging_light_correlated": {
        "pretty": "b-tag: light corr"
    },
    "BTagging_bc_uncorrelated": {
        "pretty": "b-tag: b,c uncorr"
    },
    "BTagging_light_uncorrelated": {
        "pretty": "b-tag: light uncorr"
    },
    "L1Prefiring": {
        "pretty": "L1 Prefiring"
    },
    "MuonSmearing": {
        "pretty": "Muon p_{T} Smearing"
    },
    "MuonScaling": {
        "pretty": "Muon p_{T} Scaling"
    },
    "JetEnergySmearing": {
        "pretty": "Jet Energy Smearing"
    },
    "JetEnergyScale_FlavorQCD": {
        "pretty": "JEC: Flavor QCD, corr"
    },
    "JetEnergyScale_RelativeBal": {
        "pretty": "JEC: Relative Balance, corr"
    },
    "JetEnergyScale_HF": {
        "pretty": "JEC: HF, corr"
    },
    "JetEnergyScale_BBEC1": {
        "pretty": "JEC: BBEC1, corr"
    },
    "JetEnergyScale_EC2": {
        "pretty": "JEC: EC2, corr"
    },
    "JetEnergyScale_Absolute": {
        "pretty": "JEC: Absolute, corr"
    },
    "JetEnergyScale_RelativeSample_Uncor": {
        "pretty": "JEC: Relative Sample, uncorr"
    },
    "JetEnergyScale_HF_Uncor": {
        "pretty": "JEC: HF, uncorr"
    },
    "JetEnergyScale_BBEC1_Uncor": {
        "pretty": "JEC: BBEC1, uncorr"
    },
    "JetEnergyScale_EC2_Uncor": {
        "pretty": "JEC: EC2, uncorr"
    },
    "JetEnergyScale_Absolute_Uncor": {
        "pretty": "JEC: Absolute, uncorr"
    },
}

syst_group_sub = {

    "JetEnergySmearing": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "Jet Energy Resolution"
    },
    "Norm_uncorrelated": {
        "input": ["2016", "2017", "2018"],
        "pretty": "Luminosity: Uncorrelated"
    },
    "JetEnergyScale_RelativeSample_Uncor": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "JEC: Relative Sample, uncorr"
    },
    "JetEnergyScale_HF_Uncor": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "JEC: HF, uncorr"
    },
    "JetEnergyScale_BBEC1_Uncor": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "JEC: BBEC1, uncorr"
    },
    "JetEnergyScale_EC2_Uncor": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "JEC: EC2, uncorr"
    },
    "JetEnergyScale_Absolute_Uncor": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "JEC: Absolute, uncorr"
    },
    "MuonEffReco_stat": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "Muon Efficiency (Reco): Stat. variation"
    },
    "MuonEffId_stat": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "Muon Efficiency (ID): Stat. variation"
    },
    "MuonEffIso_stat": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "Muon Efficiency (Iso): Stat. variation"
    },
    "MuonEffTrigData_stat": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "Muon Efficiency (Trig): Data Stat. variation"
    },
    "MuonEffTrigMC_stat": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "Muon Efficiency (Trig): MC Stat. variation"
    },
    "BTagging_bc_uncorrelated": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "b-tag: b,c uncorr"
    },
    "BTagging_light_uncorrelated": {
        "input": ["2016_preVFP", "2016_postVFP", "2017", "2018"],
        "pretty": "b-tag: light uncorr"
    },
}

syst_group_subsub = {
    "MuonEffReco":{
        "input": ["MuonEffReco_stat", "MuonEffReco_tagIso", "MuonEffReco_massRange"],
        "pretty": "Muon Efficiency (Reco)"
    },
    "MuonEffId":{
        "input": ["MuonEffId_stat", "MuonEffId_tagIso", "MuonEffId_massRange"],
        "pretty": "Muon Efficiency (ID)"
    },
    "MuonEffIso":{
        "input": ["MuonEffIso_stat", "MuonEffIso_tagIso", "MuonEffIso_massRange"],
        "pretty": "Muon Efficiency (Iso)"
    },
    "MuonEffTrig":{
        "input": ["MuonEffTrigData_stat", "MuonEffTrigData_tagIso", "MuonEffTrigData_massRange", "MuonEffTrigMC_stat", "MuonEffTrigMC_tagIso", "MuonEffTrigMC_massRange"],
        "pretty": "Muon Efficiency (Trig)"
    },
}

syst_group = {
    "PDF":{
        "input": ["PDF_Hessian", "PDF_alphaS", "PDF_scale"],
        "pretty": "PDF"
    },
    "Luminosity":{
        "input": ["Norm_uncorrelated", "Norm_correlated_161718", "Norm_correlated_1718"],
        "pretty": "Luminosity"
    },
    "PileUp":{
        "input": ["PileUpReweighting"],
        "pretty": "Pile Up"
    },
    "MuonEff": {
        "input": ["MuonEffReco", "MuonEffId", "MuonEffIso", "MuonEffTrig"],
        "pretty": "Muon Efficiency" 
    },
    "JetPuID":{
        "input": ["JetPuID"],
        "pretty": "Jet PileUp ID"
    },
    "BTagging":{
        "input": ["BTagging_bc_correlated", "BTagging_light_correlated", "BTagging_bc_uncorrelated", "BTagging_light_uncorrelated"],
        "pretty": "b-tagging Efficiency"
    },
    "L1Prefiring":{
        "input": ["L1Prefiring"],
        "pretty": "L1 Prefiring"
    },
    "MuonSmearing":{
        "input": ["MuonSmearing"],
        "pretty": "Muon Smearing"
    },
    "MuonScaling":{
        "input": ["MuonScaling"],
        "pretty": "Muon Scaling"
    },
    "JetEnergySmearing":{
        "input": ["JetEnergySmearing"],
        "pretty": "Jet Energy Resolution"
    },
    "JetEnergyScale":{
        "input": ["JetEnergyScale_FlavorQCD", "JetEnergyScale_RelativeBal", "JetEnergyScale_HF", "JetEnergyScale_BBEC1", "JetEnergyScale_EC2", "JetEnergyScale_Absolute", "JetEnergyScale_RelativeSample_Uncor", "JetEnergyScale_HF_Uncor", "JetEnergyScale_BBEC1_Uncor", "JetEnergyScale_EC2_Uncor", "JetEnergyScale_Absolute_Uncor"],
        "pretty": "Jet Energy Scale"
    },
}

eras = ["2016_preVFP", "2016_postVFP", "2017", "2018"]

samples = {
    "Data": ["Data"],
    "DY": [
        "NNLO_MUMU_10to50",
        "NNLO_MUMU_inc",
        "NNLO_MUMU_100to200",
        "NNLO_MUMU_200to400",
        "NNLO_MUMU_400to500",
        "NNLO_MUMU_500to700",
        "NNLO_MUMU_700to800",
        "NNLO_MUMU_800to1000",
        "NNLO_MUMU_1000to1500",
        "NNLO_MUMU_1500to2000",
        "NNLO_MUMU_2000toInf",
    ],
    "DY_tautau": ["NNLO_tautau"],
    "WZ": ["WZ"],
    "ZZ": ["ZZ"],
    "GG": [
        "GGToMuMu_10to30_ElEl",
        "GGToMuMu_30to50_ElEl",
        "GGToMuMu_50to200_ElEl",
        "GGToMuMu_200to1500_ElEl",
        "GGToMuMu_1500toInf_ElEl",
        "GGToMuMu_10to30_InelElElInel",
        "GGToMuMu_30to50_InelElElInel",
        "GGToMuMu_50to200_InelElElInel",
        "GGToMuMu_200to1500_InelElElInel",
        "GGToMuMu_1500toInf_InelElElInel",
        "GGToMuMu_10to30_InelInel",
        "GGToMuMu_30to50_InelInel",
        "GGToMuMu_50to200_InelInel",
        "GGToMuMu_200to1500_InelInel",
        "GGToMuMu_1500toInf_InelInel",
    ]
}

samples_for_merger = {
    "Data": ["Data"],
    "DY": [
        "NNLO_MUMU_10to50",
        "NNLO_MUMU_inc",
        "NNLO_MUMU_100to200",
        "NNLO_MUMU_200to400",
        "NNLO_MUMU_400to500",
        "NNLO_MUMU_500to700",
        "NNLO_MUMU_700to800",
        "NNLO_MUMU_800to1000",
        "NNLO_MUMU_1000to1500",
        "NNLO_MUMU_1500to2000",
        "NNLO_MUMU_2000toInf",
    ],
    "DY_Gen": ["NNLO_MUMU"],
    "DY_Fake": ["NNLO_MUMU"],
    "ResponseMatrix": ["NNLO_MUMU"],
    "DY_tautau": ["NNLO_tautau"],
    "WZ": ["WZ"],
    "ZZ": ["ZZ"],
    "GG": [
        "GGToMuMu_10to30_ElEl",
        "GGToMuMu_30to50_ElEl",
        "GGToMuMu_50to200_ElEl",
        "GGToMuMu_200to1500_ElEl",
        "GGToMuMu_1500toInf_ElEl",
        "GGToMuMu_10to30_InelElElInel",
        "GGToMuMu_30to50_InelElElInel",
        "GGToMuMu_50to200_InelElElInel",
        "GGToMuMu_200to1500_InelElElInel",
        "GGToMuMu_1500toInf_InelElElInel",
        "GGToMuMu_10to30_InelInel",
        "GGToMuMu_30to50_InelInel",
        "GGToMuMu_50to200_InelInel",
        "GGToMuMu_200to1500_InelInel",
        "GGToMuMu_1500toInf_InelInel",
    ]
}



samples_for_CR = {
    "Data": ["Data"],
    "DY": [
        "NNLO_MUMU_10to50",
        "NNLO_MUMU_inc",
        "NNLO_MUMU_100to200",
        "NNLO_MUMU_200to400",
        "NNLO_MUMU_400to500",
        "NNLO_MUMU_500to700",
        "NNLO_MUMU_700to800",
        "NNLO_MUMU_800to1000",
        "NNLO_MUMU_1000to1500",
        "NNLO_MUMU_1500to2000",
        "NNLO_MUMU_2000toInf",
    ],
    "DY_tautau": ["NNLO_tautau"],
    "WZ": ["WZ"],
    "ZZ": ["ZZ"],
    "WW": ["WW"],
    "GG": [
        "GGToMuMu_10to30_ElEl",
        "GGToMuMu_30to50_ElEl",
        "GGToMuMu_50to200_ElEl",
        "GGToMuMu_200to1500_ElEl",
        "GGToMuMu_1500toInf_ElEl",
        "GGToMuMu_10to30_InelElElInel",
        "GGToMuMu_30to50_InelElElInel",
        "GGToMuMu_50to200_InelElElInel",
        "GGToMuMu_200to1500_InelElElInel",
        "GGToMuMu_1500toInf_InelElElInel",
        "GGToMuMu_10to30_InelInel",
        "GGToMuMu_30to50_InelInel",
        "GGToMuMu_50to200_InelInel",
        "GGToMuMu_200to1500_InelInel",
        "GGToMuMu_1500toInf_InelInel",
    ],
    "TW": [
        "ST_tW_AntiTop",
        "ST_tW_Top"
    ],
    "TT":[
        "TTTo2L2Nu"
    ]
}


xSec = {
    "NNLO_10to50": 7012.53,
    "NNLO_inc": 1925.65,
    "NNLO_100to200": 77.95,
    "NNLO_200to400": 2.78,
    "NNLO_400to500": 0.15,
    "NNLO_500to700": 0.084,
    "NNLO_700to800": 0.013,
    "NNLO_800to1000": 0.011,
    "NNLO_1000to1500": 0.006,
    "NNLO_1500to2000": 0.00081,
    "NNLO_2000toInf": 0.0002,

    "NNLO_MUMU_10to50": 7012.53,
    "NNLO_MUMU_inc": 1925.65,
    "NNLO_MUMU_100to200": 77.95,
    "NNLO_MUMU_200to400": 2.78,
    "NNLO_MUMU_400to500": 0.15,
    "NNLO_MUMU_500to700": 0.084,
    "NNLO_MUMU_700to800": 0.013,
    "NNLO_MUMU_800to1000": 0.011,
    "NNLO_MUMU_1000to1500": 0.006,
    "NNLO_MUMU_1500to2000": 0.00081,
    "NNLO_MUMU_2000toInf": 0.0002,

    "NNLO_EE_10to50": 7012.53,
    "NNLO_EE_inc": 1925.65,
    "NNLO_EE_100to200": 77.95,
    "NNLO_EE_200to400": 2.78,
    "NNLO_EE_400to500": 0.15,
    "NNLO_EE_500to700": 0.084,
    "NNLO_EE_700to800": 0.013,
    "NNLO_EE_800to1000": 0.011,
    "NNLO_EE_1000to1500": 0.006,
    "NNLO_EE_1500to2000": 0.00081,
    "NNLO_EE_2000toInf": 0.0002,
    
    "NNLO_tautau": 1164.31,

    "ST_s": 10.32,
    "ST_t_AntiTop": 80.0,
    "ST_t_Top": 134.2,
    "ST_tW_AntiTop": 39.65,
    "ST_tW_Top": 39.65,
    
    "TTTo2L2Nu": 88.51,
    
    "WJetsToLNu": 61526.7,
    
    "WW": 11.09,
    "WZ": 27.59,
    "ZZ": 12.17,

    "GGToMuMu_10to30_ElEl": 11.39,
    "GGToMuMu_30to50_ElEl": 0.6716,
    "GGToMuMu_50to200_ElEl": 0.2473,
    "GGToMuMu_200to1500_ElEl": 0.005637,
    "GGToMuMu_1500toInf_ElEl": 0.000003813,

    "GGToMuMu_10to30_InelElElInel": 10.52,
    "GGToMuMu_30to50_InelElElInel": 0.8958,
    "GGToMuMu_50to200_InelElElInel": 0.3694,
    "GGToMuMu_200to1500_InelElElInel": 0.0111,
    "GGToMuMu_1500toInf_InelElElInel": 0.000008786,

    "GGToMuMu_10to30_InelInel": 10.40,
    "GGToMuMu_30to50_InelInel": 1.171,
    "GGToMuMu_50to200_InelInel": 0.5615,
    "GGToMuMu_200to1500_InelInel": 0.02173,
    "GGToMuMu_1500toInf_InelInel": 0.00002023,

    "GGToEE_10to30_ElEl": 11.39,
    "GGToEE_30to50_ElEl": 0.6716,
    "GGToEE_50to200_ElEl": 0.2473,
    "GGToEE_200to1500_ElEl": 0.005637,
    "GGToEE_1500toInf_ElEl": 0.000003813,

    "GGToEE_10to30_InelElElInel": 10.52,
    "GGToEE_30to50_InelElElInel": 0.8958,
    "GGToEE_50to200_InelElElInel": 0.3694,
    "GGToEE_200to1500_InelElElInel": 0.0111,
    "GGToEE_1500toInf_InelElElInel": 0.000008786,

    "GGToEE_10to30_InelInel": 10.40,
    "GGToEE_30to50_InelInel": 1.171,
    "GGToEE_50to200_InelInel": 0.5615,
    "GGToEE_200to1500_InelInel": 0.02173,
    "GGToEE_1500toInf_InelInel": 0.00002023,

    "QCD_Pt-15To20_MuEnrichedPt5": 2797000.0,
    "QCD_Pt-20To30_MuEnrichedPt5": 2518000.0,
    "QCD_Pt-30To50_MuEnrichedPt5": 1361000.0,
    "QCD_Pt-50To80_MuEnrichedPt5": 377800.0,
    "QCD_Pt-80To120_MuEnrichedPt5": 88620.0,
    "QCD_Pt-120To170_MuEnrichedPt5": 21070.0,
    "QCD_Pt-170To300_MuEnrichedPt5": 7019.0,
    "QCD_Pt-300To470_MuEnrichedPt5": 622.4,
    "QCD_Pt-470To600_MuEnrichedPt5": 58.86,
    "QCD_Pt-600To800_MuEnrichedPt5": 18.22,
    "QCD_Pt-800To1000_MuEnrichedPt5": 3.25,
    "QCD_Pt-1000_MuEnrichedPt5": 1.0,
}

refLumi = {
    "2016_preVFP": 19.50,
    "2016_postVFP": 16.81,
    "2017": 42.07,
    "2018": 59.56,
    "Run2": 137.94,
}


LumiUnc = {
    "Norm_uncorrelated": {
        "2016_preVFP": [0.99, 1.01],
        "2016_postVFP": [0.99, 1.01],
        "2017": [0.98, 1.02],
        "2018": [0.985, 1.015],
    },
    "Norm_correlated_161718": {
        "2016_preVFP": [0.994, 1.006],
        "2016_postVFP": [0.994, 1.006],
        "2017": [0.991, 1.009],
        "2018": [0.98, 1.02],
    },
    "Norm_correlated_1718": {
        "2016_preVFP": [1, 1],
        "2016_postVFP": [1, 1],
        "2017": [0.994, 1.006],
        "2018": [0.998, 1.002],
    }
}
