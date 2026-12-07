import os, ROOT, sys, pickle, argparse
import uuid
import cmsstyle as CMS
import array
import uuid as uuid
import Config

ROOT.TH1.AddDirectory(False)
ROOT.TH1.SetDefaultSumw2()
ROOT.TDirectory.AddDirectory(0);

class LumiCalc():

    def __init__(self):
        self.refLumi = {
            "2016_preVFP": 19.50,
            "2016_postVFP": 16.81,
            "2017": 42.07,
            "2018": 59.56,    
        }


        self.LumiUnc = {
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

    def GetLumi(self, syst_name, iter = 0):
        
        if syst_name.find("Norm_uncorrelated") == -1 and syst_name != "Norm_correlated_161718" and syst_name != "Norm_correlated_1718":
            
            return self.refLumi["2016_preVFP"] + self.refLumi["2016_postVFP"] + self.refLumi["2017"] + self.refLumi["2018"]
        
        else:

            if syst_name.find("Norm_uncorrelated") != -1:

                if syst_name == "Norm_uncorrelated_2016":
                    return (self.refLumi["2016_preVFP"] * self.LumiUnc["Norm_uncorrelated"]["2016_preVFP"][iter - 1] + 
                            self.refLumi["2016_postVFP"] * self.LumiUnc["Norm_uncorrelated"]["2016_postVFP"][iter - 1] + 
                            self.refLumi["2017"] + 
                            self.refLumi["2018"])

                elif syst_name == "Norm_uncorrelated_2017":
                    return (self.refLumi["2016_preVFP"] + 
                            self.refLumi["2016_postVFP"] + 
                            self.refLumi["2017"] * self.LumiUnc["Norm_uncorrelated"]["2017"][iter - 1] + 
                            self.refLumi["2018"])
                
                elif syst_name == "Norm_uncorrelated_2018":
                    return (self.refLumi["2016_preVFP"] + 
                            self.refLumi["2016_postVFP"] + 
                            self.refLumi["2017"] + 
                            self.refLumi["2018"] * self.LumiUnc["Norm_uncorrelated"]["2018"][iter - 1])

                else:
                    raise ValueError(f"Invalid syst_name: {syst_name}")
            
            else:
                return (self.refLumi["2016_preVFP"] * self.LumiUnc[syst_name]["2016_preVFP"][iter - 1] + 
                        self.refLumi["2016_postVFP"] * self.LumiUnc[syst_name]["2016_postVFP"][iter - 1] + 
                        self.refLumi["2017"] * self.LumiUnc[syst_name]["2017"][iter - 1] + 
                        self.refLumi["2018"] * self.LumiUnc[syst_name]["2018"][iter - 1])

            


class SplitJet():

    def __init__(self, file_name):
        self.file_name = file_name
        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v3_Unfolded.root"), "READ")
        self.file_output = ROOT.TFile(self.file_name.replace(".root", "_v3_UnfoldedFlat.root"), "RECREATE")

        self.lumi_calc = LumiCalc()

        self.mass_bin_edges = [200, 220, 243, 273, 320, 380, 440, 510, 600, 700, 830, 1000, 1500, 4000]
        self.template_1D = ROOT.TH1D("template_1D", "", len(self.mass_bin_edges) - 1, array.array("d", self.mass_bin_edges))

        self.mass_bin_width = []

        for i in range(len(self.mass_bin_edges) - 1):
            self.mass_bin_width.append(self.mass_bin_edges[i + 1] - self.mass_bin_edges[i])

        print("Mass bin edges: ", self.mass_bin_edges)
        print("Mass bin width: ", self.mass_bin_width)

    def GetDir(self, fDir, fName):
        fDirTemp =  fDir.GetDirectory(fName)

        if not fDirTemp:
            fDirTemp = fDir.mkdir(fName)

        if not fDirTemp:
            raise RuntimeError("Cannot create output directory")

        return fDirTemp

    def Read(self, path):
        
        obj = self.file_input.Get(path)
        
        if not obj:
            raise RuntimeError(f"Missing object in input file: {path}")

        obj.SetDirectory(ROOT.nullptr)
        ROOT.SetOwnership(obj, True)
        return obj

    def GetDiffXSec(self, hist, syst_name, iter):

        lumi = self.lumi_calc.GetLumi(syst_name, iter)

        returnHist = self.template_1D.Clone(f"{hist.GetName()}_{uuid.uuid4().hex}")

        for i in range(1, 14):
            returnHist.SetBinContent(i, hist.GetBinContent(i) / (lumi * self.mass_bin_width[i - 1]))
            returnHist.SetBinError(i, hist.GetBinError(i) / (lumi * self.mass_bin_width[i - 1]))

        return returnHist
        
        
    def SplitJet(self, hist, syst_name, iter):
        
        nJet0 = self.template_1D.Clone(f"nJet0_{uuid.uuid4().hex}")
        nJet1 = self.template_1D.Clone(f"nJet1_{uuid.uuid4().hex}")
        nJet2 = self.template_1D.Clone(f"nJet2_{uuid.uuid4().hex}")

        for i in range(2, 15):
            nJet0.SetBinContent(i - 1, hist.GetBinContent(i))
            nJet0.SetBinError(i - 1, hist.GetBinError(i))
            
            nJet1.SetBinContent(i - 1, hist.GetBinContent(i + 14))
            nJet1.SetBinError(i - 1, hist.GetBinError(i + 14))
            
            nJet2.SetBinContent(i - 1, hist.GetBinContent(i + 28))
            nJet2.SetBinError(i - 1, hist.GetBinError(i + 28))

        return [
            self.GetDiffXSec(nJet0, syst_name, iter), 
            self.GetDiffXSec(nJet1, syst_name, iter), 
            self.GetDiffXSec(nJet2, syst_name, iter)
            ]

    

    def Store(self):
        for syst_name, syst_val in Config.syst_input_for_merger.items():

            if syst_name == "Nominal":

                tDir = self.GetDir(self.file_output, syst_name)
                tDirJ0 = self.GetDir(tDir, "nJet0")
                tDirJ1 = self.GetDir(tDir, "nJet1")
                tDirJ2 = self.GetDir(tDir, "nJet2")

                lHists = self.SplitJet(self.Read(f"Nominal/hUnfolded"), syst_name, 1)

                tDirJ0.cd()
                lHists[0].Write(f"hUnfolded")
                
                tDirJ1.cd()
                lHists[1].Write(f"hUnfolded")
                
                tDirJ2.cd()
                lHists[2].Write(f"hUnfolded")


            else: 

                if not syst_val["isCor"]:

                    for iTer in range(1, syst_val["Iter"] + 1):
                        for era in ["2016_preVFP", "2016_postVFP", "2017", "2018"]:

                            tDir = self.GetDir(self.file_output, f"{syst_name}_{era}")
                            tDirJ0 = self.GetDir(tDir, "nJet0")
                            tDirJ1 = self.GetDir(tDir, "nJet1")
                            tDirJ2 = self.GetDir(tDir, "nJet2")

                            lHists = self.SplitJet(self.Read(f"{syst_name}_{era}/hUnfolded_{iTer}"), syst_name, iTer)

                            tDirJ0.cd()
                            lHists[0].Write(f"hUnfolded_{iTer}")
                            tDirJ1.cd()
                            lHists[1].Write(f"hUnfolded_{iTer}")
                            tDirJ2.cd()
                            lHists[2].Write(f"hUnfolded_{iTer}")

                else: 
                    for iTer in range(1, syst_val["Iter"] + 1):

                        tDir = self.GetDir(self.file_output, f"{syst_name}")
                        tDirJ0 = self.GetDir(tDir, "nJet0")
                        tDirJ1 = self.GetDir(tDir, "nJet1")
                        tDirJ2 = self.GetDir(tDir, "nJet2")

                        lHists = self.SplitJet(self.Read(f"{syst_name}/hUnfolded_{iTer}"), syst_name, iTer)

                        tDirJ0.cd()
                        lHists[0].Write(f"hUnfolded_{iTer}")
                        tDirJ1.cd()
                        lHists[1].Write(f"hUnfolded_{iTer}")
                        tDirJ2.cd()
                        lHists[2].Write(f"hUnfolded_{iTer}")


        for era in ["2016", "2017", "2018"]:
            for iTer in range(1, 3):


                tDir = self.GetDir(self.file_output, f"Norm_uncorrelated_{era}")
                tDirJ0 = self.GetDir(tDir, "nJet0")
                tDirJ1 = self.GetDir(tDir, "nJet1")
                tDirJ2 = self.GetDir(tDir, "nJet2")

                lHists = self.SplitJet(self.Read(f"Norm_uncorrelated_{era}/hUnfolded_{iTer}"), f"Norm_uncorrelated_{era}", iTer)

                tDirJ0.cd()
                lHists[0].Write(f"hUnfolded_{iTer}")
                tDirJ1.cd()
                lHists[1].Write(f"hUnfolded_{iTer}")
                tDirJ2.cd()
                lHists[2].Write(f"hUnfolded_{iTer}")




        self.file_input.Close()



        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v2_Merged.root"), "READ")

        tGenHist = self.Read("DY_Gen/Nominal/h_dimuonMassGen")

        tHistList = self.SplitJet(tGenHist, "Nominal", 1)

        tDir = self.GetDir(self.file_output, "DY_Gen")
        tDirJ0 = self.GetDir(tDir, "nJet0")
        tDirJ1 = self.GetDir(tDir, "nJet1")
        tDirJ2 = self.GetDir(tDir, "nJet2")

        tDirJ0.cd()
        tHistList[0].Write(f"h_dimuonMassGen")
        tDirJ1.cd()
        tHistList[1].Write(f"h_dimuonMassGen")
        tDirJ2.cd()
        tHistList[2].Write(f"h_dimuonMassGen")


        self.file_output.Close()
    
