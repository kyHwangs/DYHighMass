import os, ROOT, sys, pickle, argparse
import resource
import uuid
import cmsstyle as CMS
import array
import uuid as uuid
import Config

ROOT.TH1.AddDirectory(False)
ROOT.TH1.SetDefaultSumw2()
ROOT.TDirectory.AddDirectory(0);

class PlotContainer:

    def __init__ (self, file_name, era):

        self.era = era

        self.template_1D = ROOT.TH1D("template_1D", "", 42, 0.5, 42.5)
        self.template_2D = ROOT.TH2D("template_2D", "", 42, 0.5, 42.5, 42, 0.5, 42.5)

        self.file_input = ROOT.TFile(file_name, "READ")
        self.file_output_name = file_name.replace(".root", f"_v1_Flat_{self.era}.root")
        self.file_output = ROOT.TFile(self.file_output_name, "RECREATE")

        self.NormColleection = {}

        for era in Config.eras:
            self.NormColleection[era] = {}

    def CurrentRSS_GB(self):
        with open("/proc/self/status") as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) / 1024.0 / 1024.0
        return 0.0

    def Read(self, path):
        # TFile.Get returns a fresh heap object that nobody frees unless Python owns it.
        obj = self.file_input.Get(path)
        if not obj:
            raise RuntimeError(f"Missing object in input file: {path}")
        obj.SetDirectory(ROOT.nullptr)
        ROOT.SetOwnership(obj, True)
        return obj

    def GetDir(self, fDir, fName):
        fDirTemp =  fDir.GetDirectory(fName)

        if not fDirTemp:
            fDirTemp = fDir.mkdir(fName)

        if not fDirTemp:
            raise RuntimeError("Cannot create output directory")

        return fDirTemp

    def SanityCheck(self, hist):

        returnHist = self.template_1D.Clone(hist.GetName() + "_sanityCheck" + uuid.uuid4().hex)
        
        for i in range(1, hist.GetNbinsX() + 1):
            if hist.GetBinContent(i) < 0:
                returnHist.SetBinContent(i, 0)
                returnHist.SetBinError(i, hist.GetBinError(i))
            else:
                returnHist.SetBinContent(i, hist.GetBinContent(i))
                returnHist.SetBinError(i, hist.GetBinError(i))
        
        return returnHist

    
    def DecomposeSystIter(self, histOrigin, nIter):

        hist_name = histOrigin.GetName()
        if hist_name.find("ResponseMatrix") != -1:
   
            hist_2D = self.template_2D.Clone(hist_name + uuid.uuid4().hex)

            for x_idx in range(0, 42 + 1):
                for y_idx in range(1, 42 + 1):
                    hist_2D.SetBinContent(x_idx, y_idx, histOrigin.GetBinContent(x_idx, y_idx, nIter))
                    hist_2D.SetBinError(x_idx, y_idx, histOrigin.GetBinError(x_idx, y_idx, nIter))

            return hist_2D

        else:

            hist_1D = self.template_1D.Clone(hist_name + uuid.uuid4().hex)
            
            for bin_idx in range(1, 42 + 1):
                hist_1D.SetBinContent(bin_idx, histOrigin.GetBinContent(bin_idx, nIter))
                hist_1D.SetBinError(bin_idx, histOrigin.GetBinError(bin_idx, nIter))

            return hist_1D

    def GetNormalizationFactor(self, lumi, xSec, nEvent):
        
        return (1000. * lumi * xSec) / nEvent;

    def GetSystDecomposed(self, era, systName, histList, histName, nIterMax):

        # Read each MC source once and decompose every iteration from it.
        sum_hists = [None] * nIterMax
        for mc in histList:

            hist_origin = self.Read(f"{era}/{mc}/OS/syst/{systName}/{histName}")
            gen_weight = self.Read(f"{era}/{mc}/OS/syst/{systName}/GenWeight")

            for iTer in range(1, nIterMax + 1):
                hist = self.DecomposeSystIter(hist_origin, iTer)
                nEvent = gen_weight.GetBinContent(iTer)
                hist.Scale(self.GetNormalizationFactor(Config.refLumi[era], Config.xSec[mc], nEvent))

                if sum_hists[iTer - 1] is None:
                    sum_hists[iTer - 1] = hist
                else:
                    sum_hists[iTer - 1].Add(hist)

        return sum_hists

    def GetNominal(self, era, sampleName, histList, histName):

        return_hist = None
        for mc in histList:

            hist = self.Read(f"{era}/{mc}/OS/{histName}")
            nEvent = self.Read(f"{era}/{mc}/OS/GenWeight").GetBinContent(1)
            hist.Scale(self.GetNormalizationFactor(Config.refLumi[era], Config.xSec[mc], nEvent))

            if return_hist is None:
                return_hist = hist
            else:
                return_hist.Add(hist)

        store_name = sampleName
        if histName == "dimuonMassGen": store_name = "DY_Gen"
        if histName == "dimuonMassFake": store_name = "DY_Fake"
        if histName == "h_ResponseMatrix": store_name = "ResponseMatrix"

        self.NormColleection[era][store_name] = return_hist

        return return_hist

    def WriteSyst(self, tDir, era, systName, histList, histName, outputName, nIterMax):

        hists = self.GetSystDecomposed(era, systName, histList, histName, nIterMax)
        tDir.cd()
        for iTer, hist in enumerate(hists, start=1):
            hist.Write(f"{outputName}_{iTer}")

    def GetData(self, era):

        return self.Read(f"{era}/Data/OS/h_dimuonMass")

    
    def Store(self):

        era = self.era
        tDirEra = self.GetDir(self.file_output, era)
        
        for syst_name, syst_val in Config.syst_input.items():

            # if syst_name != "Nominal":
            #     continue
            
            print(f"Processing: {era} - {syst_name}, RSS: {self.CurrentRSS_GB():.2f} GB", flush=True)
            
            for sample_name, sample_list in Config.samples.items():

                if sample_name == "Data" and syst_name == "Nominal":
                    tDirSample = self.GetDir(tDirEra, sample_name)
                    tDirSyst = self.GetDir(tDirSample, syst_name)
                    returnHist = self.GetData(era)
                    tDirSyst.cd()
                    returnHist.Write("h_dimuonMass")


                if sample_name != "Data":
                    
                    tDirSample = self.GetDir(tDirEra, sample_name)
                    tDirSyst = self.GetDir(tDirSample, syst_name)

                    if syst_name == "Nominal":
                        returnHist = self.GetNominal(era, sample_name, sample_list, "h_dimuonMass")
                        tDirSyst.cd()
                        returnHist.Write("h_dimuonMass")
                    else:
                        self.WriteSyst(tDirSyst, era, syst_name, sample_list, "h_dimuonMass", "h_dimuonMass", syst_val["Iter"])

                if sample_name == "DY":

                    tDirGen = self.GetDir(tDirEra, "DY_Gen")
                    tDirFake = self.GetDir(tDirEra, "DY_Fake")
                    tDirResponse = self.GetDir(tDirEra, "ResponseMatrix")

                    if syst_name == "Nominal":

                        tDir_GenNominal = self.GetDir(tDirGen, "Nominal")
                        returnHist = self.GetNominal(era, sample_name, sample_list, "dimuonMassGen")
                        tDir_GenNominal.cd()
                        returnHist.Write("h_dimuonMassGen")

                        tDir_FakeNominal = self.GetDir(tDirFake, "Nominal")
                        returnHist = self.GetNominal(era, sample_name, sample_list, "dimuonMassFake")
                        tDir_FakeNominal.cd()
                        returnHist.Write("h_dimuonMassFake")

                        tDir_ResponseNominal = self.GetDir(tDirResponse, "Nominal")
                        returnHist = self.GetNominal(era, sample_name, sample_list, "h_ResponseMatrix")
                        tDir_ResponseNominal.cd()
                        returnHist.Write("h_ResponseMatrix")

                    else:

                        self.WriteSyst(self.GetDir(tDirGen, syst_name), era, syst_name, sample_list, "dimuonMassGen", "h_dimuonMassGen", syst_val["Iter"])
                        self.WriteSyst(self.GetDir(tDirFake, syst_name), era, syst_name, sample_list, "dimuonMassFake", "h_dimuonMassFake", syst_val["Iter"])
                        self.WriteSyst(self.GetDir(tDirResponse, syst_name), era, syst_name, sample_list, "h_ResponseMatrix", "h_ResponseMatrix", syst_val["Iter"])

        # print(self.NormColleection)

        for NormSyst in ["Norm_uncorrelated", "Norm_correlated_161718", "Norm_correlated_1718"]:
            for sample_name, sample_list in Config.samples_for_merger.items():
                if sample_name == "Data":
                    continue

                tDirSample = self.GetDir(tDirEra, sample_name)
                tDirSyst = self.GetDir(tDirSample, NormSyst)
                
                inputName = "h_dimuonMass"
                outputName = "h_dimuonMass"
                
                if sample_name == "DY_Gen": 
                    inputName = "dimuonMassGen"
                    outputName = "h_dimuonMassGen"
                
                if sample_name == "DY_Fake": 
                    inputName = "dimuonMassFake"
                    outputName = "h_dimuonMassFake"
                
                if sample_name == "ResponseMatrix": 
                    inputName = "h_ResponseMatrix"
                    outputName = "h_ResponseMatrix"

                hist = self.NormColleection[era][sample_name].Clone(f"h_dimuonMass_{NormSyst}_{uuid.uuid4().hex}")
                
                hist1 = hist.Clone(f"h_dimuonMass_{NormSyst}_{uuid.uuid4().hex}")
                hist2 = hist.Clone(f"h_dimuonMass_{NormSyst}_{uuid.uuid4().hex}")
                
                if Config.LumiUnc[NormSyst][era][0] != 1:
                    hist1.Scale(Config.LumiUnc[NormSyst][era][0])
                    hist2.Scale(Config.LumiUnc[NormSyst][era][1])

                tDirSyst.cd()
                hist1.Write(f"{outputName}_1")
                hist2.Write(f"{outputName}_2")


        self.file_input.Close()
        self.file_output.Close()

