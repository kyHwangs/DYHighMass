import os, ROOT, sys, pickle, argparse
import uuid
import cmsstyle as CMS
import array
import uuid as uuid
import Config
import SingleHistEngine as SHE

ROOT.TH1.AddDirectory(False)
ROOT.TH1.SetDefaultSumw2()
ROOT.TDirectory.AddDirectory(0);

class GetSystematic():

    def Read(self, path):
        
        obj = self.file_input.Get(path)
        
        if not obj:
            raise RuntimeError(f"Missing object in input file: {path}")

        obj.SetDirectory(ROOT.nullptr)
        ROOT.SetOwnership(obj, True)
        return obj

    def __init__(self, file_name):
        self.file_name = file_name
        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v3_UnfoldedFlat.root"), "READ")
        self.file_output = ROOT.TFile(self.file_name.replace(".root", "_v4_Systematic.root"), "RECREATE")

        self.mass_bin_edges = [200, 220, 243, 273, 320, 380, 440, 510, 600, 700, 830, 1000, 1500, 4000]
        self.template_1D = ROOT.TH1D("template_1D", "", len(self.mass_bin_edges) - 1, array.array("d", self.mass_bin_edges))

        self.hist_Nominal = [
            self.Read("Nominal/nJet0/hUnfolded"), 
            self.Read("Nominal/nJet1/hUnfolded"), 
            self.Read("Nominal/nJet2/hUnfolded")
            ]

        self.hist_NominalVar = [
            {"Nominal" : self.hist_Nominal[0]},
            {"Nominal" : self.hist_Nominal[1]},
            {"Nominal" : self.hist_Nominal[2]},
        ]

        self.vBasic = {
            "xLog": True,
            "yLog": True,
            "lumi": 137.94,
            "xMin": 200,
            "xMax": 4000,
            "AutoYRange": True,
            "AutoRatioYRange": True,
            "xTitle": "m_{#mu#mu} [GeV]",
            "yTitle": "d#sigma/dm [fb/GeV]",
            "rTitle": "Ratio",
            "outputPath": "./temp.pdf",
            "latex": [],
            "hist": {},
        }

        self.vSystematic = {
            "xLog": True,
            "yLog": False,
            "lumi": 137.94,
            "xMin": 200,
            "xMax": 4000,
            "AutoYRange": True,
            "AutoRatioYRange": True,
            "xTitle": "m_{#mu#mu} [GeV]",
            "yTitle": "Rel. Uncertainty",
            "rTitle": "Ratio",
            "outputPath": "./temp.pdf",
            "latex": [],
            "hist": {},
        }

    def MakeUncertaintyEnvelope(self, lHist):

        returnHist = self.template_1D.Clone(f"aHist_{uuid.uuid4().hex}")

        for idx in range(1, returnHist.GetNbinsX() + 1):
            sum_sq = sum(aHist.GetBinContent(idx) ** 2 for aHist in lHist)
            returnHist.SetBinContent(idx, sum_sq ** 0.5)

        return returnHist

    def GetDir(self, fDir, fName):
        fDirTemp =  fDir.GetDirectory(fName)

        if not fDirTemp:
            fDirTemp = fDir.mkdir(fName)

        if not fDirTemp:
            raise RuntimeError("Cannot create output directory")

        return fDirTemp


    def GetMax(self, lHist, nominal):
        
        if len(lHist) < 2:
            raise ValueError(f"GetMax: more than one histogram is allowed, only have {len(lHist)}")

        returnHist = self.template_1D.Clone(f"aHist_{uuid.uuid4().hex}")

        for idx in range(1, returnHist.GetNbinsX() + 1):

            max_diff = -9999
            
            for aHist in lHist:
                if abs(aHist.GetBinContent(idx) - nominal.GetBinContent(idx)) > max_diff:
                    max_diff = abs(aHist.GetBinContent(idx) - nominal.GetBinContent(idx))

            returnHist.SetBinContent(idx, max_diff)

        for idx in range(1, returnHist.GetNbinsX() + 1):
            returnHist.SetBinContent(idx, returnHist.GetBinContent(idx) / nominal.GetBinContent(idx))

        return returnHist
    
    def GetDiff(self, lHist, nominal):

        if len(lHist) != 1:
            raise ValueError(f"GetDiff: only one histogram is allowed, only have {len(lHist)}")

        aHist = lHist[0]
        returnHist = self.template_1D.Clone(f"aHist_{uuid.uuid4().hex}")

        for idx in range(1, returnHist.GetNbinsX() + 1):
            returnHist.SetBinContent(idx, abs(aHist.GetBinContent(idx) - nominal.GetBinContent(idx)))

        for idx in range(1, returnHist.GetNbinsX() + 1):
            returnHist.SetBinContent(idx, returnHist.GetBinContent(idx) / nominal.GetBinContent(idx))

        return returnHist

    def GetEnsemble(self, lHist, nominal):

        if len(lHist) != 100:
            raise ValueError(f"GetEnsemble: 100 histograms are required, only have {len(lHist)}")

        histMap = []
        for idx in range(1, lHist[0].GetNbinsX() + 1):
            histMap.append(ROOT.TH1D(f"histMap_{idx}", "", 10000, -1, 1))

        for idx in range(1, lHist[0].GetNbinsX() + 1):
            for aHist in lHist:
                histMap[idx - 1].Fill((aHist.GetBinContent(idx) - nominal.GetBinContent(idx)) / nominal.GetBinContent(idx))

        returnHist = self.template_1D.Clone(f"aHist_{uuid.uuid4().hex}")

        for idx in range(1, lHist[0].GetNbinsX() + 1):
            returnHist.SetBinContent(idx, histMap[idx - 1].GetStdDev())

        return returnHist
    
    def GetEnsembleAdd(self, lHist, nominal):

        if len(lHist) != 100:
            raise ValueError(f"GetEnsembleAdd: 100 histograms are required, only have {len(lHist)}")


        returnHist = self.template_1D.Clone(f"aHist_{uuid.uuid4().hex}")
        
        sigma5 = []
        for idx in range(1, returnHist.GetNbinsX() + 1):
            nom = nominal.GetBinContent(idx)
            rel = [aHist.GetBinContent(idx) / nom - 1. for aHist in lHist]
            sigma5.append(5. * (sum(r ** 2 for r in rel) / len(rel)) ** 0.5)

        for idx in range(1, returnHist.GetNbinsX() + 1):
            nom = nominal.GetBinContent(idx)
            sum_sq = 0
            for aHist in lHist:
                tempNum = aHist.GetBinContent(idx)

                if (abs(tempNum - nom) / nom < sigma5[idx - 1]):
                    sum_sq += (tempNum - nom) ** 2
            
            returnHist.SetBinContent(idx, sum_sq ** 0.5 / nom)

        return returnHist


    def Store(self):

        name_sample = ["down", "up"]

        nJetLatex = ["N_{Jet} = 0", "N_{Jet} = 1", "N_{Jet} #geq 2"]

        for iJet in range(3):
            tNominal = self.hist_Nominal[iJet]
            tJetStr = f"nJet{iJet}"
            for syst_name, syst_val in Config.syst_input_for_merger.items():
            
                if syst_name == "Nominal":
                    continue

                if not syst_val["isCor"]:
                    for era in ["2016_preVFP", "2016_postVFP", "2017", "2018"]:

                        syst_name_era = f"{syst_name}_{era}"

                        tDir = self.GetDir(self.file_output, syst_name_era)

                        lhist = []
                        vHist = self.hist_NominalVar[iJet].copy()

                        for iTer in range(1, syst_val["Iter"] + 1):
                            tmpHist = self.Read(f"{syst_name_era}/{tJetStr}/hUnfolded_{iTer}")
                            lhist.append(tmpHist)

                            if syst_val["Iter"] == 2:
                                vHist[f"{name_sample[iTer - 1]}"] = tmpHist
                            elif syst_val["Iter"] > 2 and syst_val["Iter"] < 100:
                                vHist[f"Case {iTer}"] = tmpHist
                            else:
                                vHist[f"h_{iTer}"] = tmpHist

                        h_Uncertainty = None

                        if syst_val["method"] == "Max":
                            h_Uncertainty = self.GetMax(lhist, tNominal)
                        
                        elif syst_val["method"] == "diff":
                            h_Uncertainty = self.GetDiff(lhist, tNominal)
                        
                        elif syst_val["method"] == "Ensemble":
                            h_Uncertainty = self.GetEnsemble(lhist, tNominal)
                        
                        elif syst_val["method"] == "EnsembleAdd":
                            h_Uncertainty = self.GetEnsembleAdd(lhist, tNominal)
                        else:
                            raise ValueError(f"Invalid method: {syst_val['method']}")

                        vCase = self.vBasic.copy()
                        vCase["hist"] = vHist
                        vCase["latex"] = [f"{syst_name_era}", nJetLatex[iJet]]
                        vCase["outputPath"] = f"./plots/{syst_name_era}_{tJetStr}.pdf"

                        vCanvas_Double = SHE.GetDiCanvas(vCase)

                        tDir.cd()
                        h_Uncertainty.Write(f"h_Uncertainty_{tJetStr}")
                
                else:
                    tDir = self.GetDir(self.file_output, syst_name)

                    lhist = []
                    vHist = self.hist_NominalVar[iJet].copy()

                    for iTer in range(1, syst_val["Iter"] + 1):
                        tmpHist = self.Read(f"{syst_name}/{tJetStr}/hUnfolded_{iTer}")
                        lhist.append(tmpHist)

                        if syst_val["Iter"] == 2:
                            vHist[f"{name_sample[iTer - 1]}"] = tmpHist
                        elif syst_val["Iter"] > 2 and syst_val["Iter"] < 100:
                            vHist[f"Case {iTer}"] = tmpHist
                        else:
                            vHist[f"h_{iTer}"] = tmpHist

                    h_Uncertainty = None

                    if syst_val["method"] == "Max":
                        h_Uncertainty = self.GetMax(lhist, tNominal)
                    
                    elif syst_val["method"] == "diff":
                        h_Uncertainty = self.GetDiff(lhist, tNominal)
                    
                    elif syst_val["method"] == "Ensemble":
                        h_Uncertainty = self.GetEnsemble(lhist, tNominal)
                    
                    elif syst_val["method"] == "EnsembleAdd":
                        h_Uncertainty = self.GetEnsembleAdd(lhist, tNominal)
                    else:
                        raise ValueError(f"Invalid method: {syst_val['method']}")

                    vCase = self.vBasic.copy()
                    vCase["hist"] = vHist
                    vCase["latex"] = [f"{syst_name}", nJetLatex[iJet]]
                    vCase["outputPath"] = f"./plots/{syst_name}_{tJetStr}.pdf"

                    vCanvas_Double = SHE.GetDiCanvas(vCase)

                    tDir.cd()
                    h_Uncertainty.Write(f"h_Uncertainty_{tJetStr}")

        for iJet in range(3):
            tNominal = self.hist_Nominal[iJet]
            tJetStr = f"nJet{iJet}"

            for era in ["2016", "2017", "2018"]:
            
                tDir = self.GetDir(self.file_output, f"Norm_uncorrelated_{era}")

                lhist = []
                vHist = self.hist_NominalVar[iJet].copy()

                for iTer in range(1, 3):
                    tmpHist = self.Read(f"Norm_uncorrelated_{era}/{tJetStr}/hUnfolded_{iTer}")
                    lhist.append(tmpHist)
                
                vHist["down"] = lhist[0]
                vHist["up"] = lhist[1]
            
                h_Uncertainty = self.GetMax(lhist, tNominal)

                vCase = self.vBasic.copy()
                vCase["hist"] = vHist
                vCase["latex"] = [f"Norm_uncorrelated_{era}", nJetLatex[iJet]]
                vCase["outputPath"] = f"./plots/Norm_uncorrelated_{era}_{tJetStr}.pdf"

                vCanvas_Double = SHE.GetDiCanvas(vCase)

                tDir.cd()
                h_Uncertainty.Write(f"h_Uncertainty_{tJetStr}")

        self.file_input.Close()
        self.file_output.Close()

        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v4_Systematic.root"), "UPDATE")

        for iJet in range(3):
            tNominal = self.hist_Nominal[iJet]
            tJetStr = f"nJet{iJet}"


            for syst_name, syst_val in Config.syst_group_sub.items():

                tDir = self.GetDir(self.file_input, syst_name)

                tLatex = syst_val["pretty"]

                vHist = {}
                lhist = []

                for era in syst_val["input"]:
                    tmpHist = self.Read(f"{syst_name}_{era}/h_Uncertainty_{tJetStr}")
                    lhist.append(tmpHist)
                    vHist[era] = tmpHist

                totalUnc = self.MakeUncertaintyEnvelope(lhist)
                vHist["Total"] = totalUnc

                vCase = self.vSystematic.copy()
                vCase["hist"] = vHist
                vCase["latex"] = [f"{tLatex}", nJetLatex[iJet]]
                vCase["outputPath"] = f"./plots/{syst_name}_{tJetStr}.pdf"

                vCanvas_Double = SHE.GetSingleCanvas(vCase)

                tDir.cd()
                totalUnc.Write(f"h_Uncertainty_{tJetStr}")

        self.file_input.Close()
        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v4_Systematic.root"), "UPDATE")

        for iJet in range(3):
            tNominal = self.hist_Nominal[iJet]
            tJetStr = f"nJet{iJet}"


            for syst_name, syst_val in Config.syst_group_subsub.items():

                tDir = self.GetDir(self.file_input, syst_name)

                tLatex = syst_val["pretty"]

                vHist = {}
                lhist = []

                for input_name in syst_val["input"]:
                    tmpHist = self.Read(f"{input_name}/h_Uncertainty_{tJetStr}")
                    lhist.append(tmpHist)
                    vHist[Config.syst_input_for_merger[input_name]["pretty"]] = tmpHist

                totalUnc = self.MakeUncertaintyEnvelope(lhist)
                vHist["Total"] = totalUnc

                vCase = self.vSystematic.copy()
                vCase["hist"] = vHist
                vCase["latex"] = [f"{tLatex}", nJetLatex[iJet]]
                vCase["outputPath"] = f"./plots/{syst_name}_{tJetStr}.pdf"

                vCanvas_Double = SHE.GetSingleCanvas(vCase)

                tDir.cd()
                totalUnc.Write(f"h_Uncertainty_{tJetStr}")

        self.file_input.Close()
        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v4_Systematic.root"), "UPDATE")

        for iJet in range(3):
            tNominal = self.hist_Nominal[iJet]
            tJetStr = f"nJet{iJet}"


            for syst_name, syst_val in Config.syst_group.items():

                tDir = self.GetDir(self.file_input, syst_name)

                tLatex = syst_val["pretty"]

                vHist = {}
                lhist = []

                for input_name in syst_val["input"]:
                    tmpHist = self.Read(f"{input_name}/h_Uncertainty_{tJetStr}")
                    lhist.append(tmpHist)
                    vHist[Config.syst_pretty[input_name]["pretty"]] = tmpHist

                totalUnc = self.MakeUncertaintyEnvelope(lhist)
                vHist["Total"] = totalUnc

                vCase = self.vSystematic.copy()
                vCase["hist"] = vHist
                vCase["latex"] = [f"{tLatex}", nJetLatex[iJet]]
                vCase["outputPath"] = f"./plots/{syst_name}_{tJetStr}.pdf"

                vCanvas_Double = SHE.GetSingleCanvas(vCase)

                tDir.cd()
                totalUnc.Write(f"h_Uncertainty_{tJetStr}")

        self.file_input.Close()
        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v4_Systematic.root"), "UPDATE")


        StatUncDir = ROOT.TFile(f"./root/Nominal_Unc.root", "READ")
        for iJet in range(3):
            tNominal = self.hist_Nominal[iJet]
            tJetStr = f"nJet{iJet}"

            hStatData = StatUncDir.Get(f"hStatData_{tJetStr}")
            hStatMC = StatUncDir.Get(f"hStatMC_{tJetStr}")

            vHist = {}
            lhist = []

            tDir = self.GetDir(self.file_input, "Total")
            for syst_name, syst_val in Config.syst_group.items():

                tmpHist = self.Read(f"{syst_name}/h_Uncertainty_{tJetStr}")
                lhist.append(tmpHist)
                vHist[syst_val["pretty"]] = tmpHist
            
            totalUnc = self.MakeUncertaintyEnvelope(lhist)
            vHist["Total"] = totalUnc

            vCase = self.vSystematic.copy()
            vCase["hist"] = vHist
            vCase["latex"] = [f"Total Unc.", nJetLatex[iJet]]
            vCase["AdditionalHist"] = {
                "Stat. Unc. Data": hStatData,
                "Stat. Unc. MC": hStatMC,
            }
            vCase["yRangeMode"] = "all"
            vCase["outputPath"] = f"./plots/Total_{tJetStr}.pdf"

            vCanvas_Double = SHE.GetSingleCanvas(vCase)

            vCase["yRangeMode"] = "ref"
            vCase["outputPath"] = f"./plots/Total_{tJetStr}_zoom.pdf"

            vCanvas_Double = SHE.GetSingleCanvas(vCase)

            vCase["yRangeMode"] = "all"
            vCase["yLog"] = True
            vCase["outputPath"] = f"./plots/Total_{tJetStr}_log.pdf"

            vCanvas_Double = SHE.GetSingleCanvas(vCase)

            tDir.cd()
            totalUnc.Write(f"h_Uncertainty_{tJetStr}")

        self.file_input.Close()




