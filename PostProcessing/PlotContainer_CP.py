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

    def __init__ (self, file_name):

        self.template_1D = ROOT.TH1D("template_1D", "", 42, 0.5, 42.5)
        self.template_2D = ROOT.TH2D("template_2D", "", 42, 0.5, 42.5, 42, 0.5, 42.5)

        self.file_input = ROOT.TFile(file_name, "READ")

        self.file_output_name = file_name.replace(".root", f"_v1_Flat.root")
        self.file_output = ROOT.TFile(self.file_output_name, "RECREATE")

        self.file_outputV2_name = file_name.replace(".root", f"_v2_merged.root")
        self.file_outputV2 = ROOT.TFile(self.file_outputV2_name, "RECREATE")

        self.file_outputV3_name = "./root/DD_BKG.root"
        self.file_outputV3 = ROOT.TFile(self.file_outputV3_name, "RECREATE")

        self.NormColleection = {}

        for era in Config.eras:
            self.NormColleection[era] = {}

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

    def GetNormalizationFactor(self, lumi, xSec, nEvent):
        
        return (1000. * lumi * xSec) / nEvent;
    
    def GetPlots(self, era, region, sampleName, histList, histName, nIter = 0):
        
        store_hist = []
        for mc in histList:

            hist = self.file_input.Get(f"{era}/{mc}/{region}/{histName}").Clone(f"h_dimuonMass_{sampleName}_{region}_{mc}_{era}")
            nEvent = self.file_input.Get(f"{era}/{mc}/{region}/GenWeight").GetBinContent(1)
            hist.Scale(self.GetNormalizationFactor(Config.refLumi[era], Config.xSec[mc], nEvent))
            store_hist.append(hist)
        
        return_hist = store_hist[0]
        if len(store_hist) > 1:
            for aHist in store_hist[1:]:
                return_hist.Add(aHist)

        store_name = sampleName
        if histName == "dimuonMassGen": store_name = "DY_Gen"
        if histName == "dimuonMassFake": store_name = "DY_Fake"
        if histName == "h_ResponseMatrix": store_name = "ResponseMatrix"

        self.NormColleection[era][store_name] = return_hist
        
        return return_hist

    def GetSStoOS(self, DATAONLY_OS_inv, DATAONLY_SS_inv):
        
        returnHist = DATAONLY_OS_inv.Clone(f"h_dimuonMass_factor_SStoOS_{uuid.uuid4().hex}")
        returnHist.Reset("ICESM");


        rebin_edges = array.array("d", [0.5, 1.5, 2.5, 4.5, 6.5, 8.5, 10.5, 12.5, 14.5, 15.5, 16.5, 18.5, 20.5, 22.5, 24.5, 26.5, 28.5, 29.5, 30.5, 32.5, 34.5, 36.5, 38.5, 40.5, 42.5])
        DATAONLY_OS_inv_rebin = DATAONLY_OS_inv.Rebin(len(rebin_edges) - 1, f"{DATAONLY_OS_inv.GetName()}_rebin_{uuid.uuid4().hex}", rebin_edges)
        DATAONLY_SS_inv_rebin = DATAONLY_SS_inv.Rebin(len(rebin_edges) - 1, f"{DATAONLY_SS_inv.GetName()}_rebin_{uuid.uuid4().hex}", rebin_edges)

        tempHist = DATAONLY_OS_inv_rebin.Clone(f"{DATAONLY_OS_inv.GetName()}_temp_{uuid.uuid4().hex}")
        tempHist.Divide(DATAONLY_SS_inv_rebin)

        for i in range(1, returnHist.GetNbinsX() + 1):
            returnHist.SetBinContent(i, tempHist.GetBinContent(tempHist.FindBin(i)))
            returnHist.SetBinError(i, tempHist.GetBinError(tempHist.FindBin(i)))


        
        # num = [0, 0, 0]
        # den = [0, 0, 0]
        # for i in range(2, 15):
        #     num[0] += DATAONLY_OS_inv.GetBinContent(i)
        #     num[1] += DATAONLY_OS_inv.GetBinContent(i + 14)
        #     num[2] += DATAONLY_OS_inv.GetBinContent(i + 28)
            
        #     den[0] += DATAONLY_SS_inv.GetBinContent(i)
        #     den[1] += DATAONLY_SS_inv.GetBinContent(i + 14)
        #     den[2] += DATAONLY_SS_inv.GetBinContent(i + 28)
        
        # for i in range(1, 15):
        #     returnHist.SetBinContent(i, num[0] / den[0])
        #     returnHist.SetBinError(i, 1.)

        #     returnHist.SetBinContent(i + 14, num[1] / den[1])
        #     returnHist.SetBinError(i + 14, 1.)

        #     returnHist.SetBinContent(i + 28, num[2] / den[2])
        #     returnHist.SetBinError(i + 28, 1.)

        return returnHist

        
    

    def GetData(self, era, region):

        return self.file_input.Get(f"{era}/Data/{region}/h_dimuonMass").Clone(f"h_dimuonMass_data_{uuid.uuid4().hex}")

    
    def Store(self):

        for era in Config.eras:
            
            tDirEra = self.GetDir(self.file_output, era)

            for region in ["OS", "SS", "OS_inverted", "SS_inverted"]:
                for sample_name, sample_list in Config.samples_for_CR.items():

                    rss_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024
                    print(f"Processing: {era} - {region} - {sample_name}, RSS: {rss_gb:.2f} GB")

                    if sample_name == "Data":
                        tDirSample = self.GetDir(tDirEra, sample_name)
                        tDirRegion = self.GetDir(tDirSample, region)
                        returnHist = self.GetData(era, region)
                        tDirRegion.cd()
                        returnHist.Write("h_dimuonMass")


                    else:
                        
                            tDirSample = self.GetDir(tDirEra, sample_name)
                            tDirRegion = self.GetDir(tDirSample, region)
                            returnHist = self.GetPlots(era, region, sample_name, sample_list, "h_dimuonMass")
                            tDirRegion.cd()
                            returnHist.Write("h_dimuonMass")

        outputName = self.file_output.GetName()
        self.file_output.Close()
        self.file_input.Close()
        self.file_output = ROOT.TFile(outputName, "READ")

        for region in ["OS", "SS", "OS_inverted", "SS_inverted"]:
            for sample_name, sample_list in Config.samples_for_CR.items():

                tDirSample = self.GetDir(self.file_outputV2, sample_name)
                tDirRegion = self.GetDir(tDirSample, region)

                hHist_2016_preVFP = self.file_output.Get(f"2016_preVFP/{sample_name}/{region}/h_dimuonMass").Clone(f"h_dimuonMass_{sample_name}_{region}_2016_preVFP")
                hHist_2016_postVFP = self.file_output.Get(f"2016_postVFP/{sample_name}/{region}/h_dimuonMass")
                hHist_2017 = self.file_output.Get(f"2017/{sample_name}/{region}/h_dimuonMass")
                hHist_2018 = self.file_output.Get(f"2018/{sample_name}/{region}/h_dimuonMass")

                hHist_2016_preVFP.Add(hHist_2016_postVFP)
                hHist_2016_preVFP.Add(hHist_2017)
                hHist_2016_preVFP.Add(hHist_2018)

                tDirRegion.cd()
                hHist_2016_preVFP.Write("h_dimuonMass")

        self.file_outputV2.Close()
        self.file_output.Close()

        self.file_outputV2 = ROOT.TFile(self.file_outputV2_name, "READ")

        TT = self.file_outputV2.Get("TT/OS/h_dimuonMass").Clone(f"h_dimuonMass_EMU_BKG_{uuid.uuid4().hex}")
        TT.Add(self.file_outputV2.Get("TW/OS/h_dimuonMass"))
        TT.Add(self.file_outputV2.Get("WW/OS/h_dimuonMass"))

        self.file_outputV3.cd()
        TT.Write("h_TTTWWW")

        DATA_SS_inv = self.file_outputV2.Get("Data/SS_inverted/h_dimuonMass").Clone(f"h_dimuonMass_data_SS_inverted_{uuid.uuid4().hex}")

        MC_SS_inv = self.file_outputV2.Get("DY_tautau/SS_inverted/h_dimuonMass").Clone(f"h_dimuonMass_MC_SS_inverted_{uuid.uuid4().hex}")
        MC_SS_inv.Add(self.file_outputV2.Get("WZ/SS_inverted/h_dimuonMass"))
        MC_SS_inv.Add(self.file_outputV2.Get("ZZ/SS_inverted/h_dimuonMass"))
        MC_SS_inv.Add(self.file_outputV2.Get("WW/SS_inverted/h_dimuonMass"))
        MC_SS_inv.Add(self.file_outputV2.Get("TW/SS_inverted/h_dimuonMass"))
        MC_SS_inv.Add(self.file_outputV2.Get("TT/SS_inverted/h_dimuonMass"))
        MC_SS_inv.Add(self.file_outputV2.Get("GG/SS_inverted/h_dimuonMass"))

        DATAONLY_SS_inv = DATA_SS_inv.Clone(f"h_dimuonMass_data_SS_inverted_{uuid.uuid4().hex}")
        DATAONLY_SS_inv.Add(MC_SS_inv, -1)
        DATAONLY_SS_inv = self.SanityCheck(DATAONLY_SS_inv)

        DATA_OS_inv = self.file_outputV2.Get("Data/OS_inverted/h_dimuonMass").Clone(f"h_dimuonMass_data_OS_inverted_{uuid.uuid4().hex}")
        
        MC_OS_inv = self.file_outputV2.Get("DY_tautau/OS_inverted/h_dimuonMass").Clone(f"h_dimuonMass_MC_OS_inverted_{uuid.uuid4().hex}")
        MC_OS_inv.Add(self.file_outputV2.Get("WZ/OS_inverted/h_dimuonMass"))
        MC_OS_inv.Add(self.file_outputV2.Get("ZZ/OS_inverted/h_dimuonMass"))
        MC_OS_inv.Add(self.file_outputV2.Get("WW/OS_inverted/h_dimuonMass"))
        MC_OS_inv.Add(self.file_outputV2.Get("TW/OS_inverted/h_dimuonMass"))
        MC_OS_inv.Add(self.file_outputV2.Get("TT/OS_inverted/h_dimuonMass"))
        MC_OS_inv.Add(self.file_outputV2.Get("GG/OS_inverted/h_dimuonMass"))

        DATAONLY_OS_inv = DATA_OS_inv.Clone(f"h_dimuonMass_data_OS_inverted_{uuid.uuid4().hex}")
        DATAONLY_OS_inv.Add(MC_OS_inv, -1)
        DATAONLY_OS_inv = self.SanityCheck(DATAONLY_OS_inv)

        # FACTOR_SStoOS = DATAONLY_OS_inv.Clone(f"h_dimuonMass_factor_SStoOS_{uuid.uuid4().hex}")
        # FACTOR_SStoOS.Divide(DATAONLY_SS_inv)
        
        FACTOR_SStoOS = self.GetSStoOS(DATAONLY_OS_inv, DATAONLY_SS_inv)

        DATA_SS = self.file_outputV2.Get("Data/SS/h_dimuonMass").Clone(f"h_dimuonMass_data_SS_{uuid.uuid4().hex}")

        MC_SS = self.file_outputV2.Get("DY_tautau/SS/h_dimuonMass").Clone(f"h_dimuonMass_MC_SS_{uuid.uuid4().hex}")
        MC_SS.Add(self.file_outputV2.Get("WZ/SS/h_dimuonMass"))
        MC_SS.Add(self.file_outputV2.Get("ZZ/SS/h_dimuonMass"))
        MC_SS.Add(self.file_outputV2.Get("WW/SS/h_dimuonMass"))
        MC_SS.Add(self.file_outputV2.Get("TW/SS/h_dimuonMass"))
        MC_SS.Add(self.file_outputV2.Get("TT/SS/h_dimuonMass"))
        MC_SS.Add(self.file_outputV2.Get("GG/SS/h_dimuonMass"))

        DATAONLY_SS = DATA_SS.Clone(f"h_dimuonMass_data_SS_{uuid.uuid4().hex}")
        DATAONLY_SS.Add(MC_SS, -1)
        DATAONLY_SS = self.SanityCheck(DATAONLY_SS)

        DD_OS_FAKE = DATAONLY_SS.Clone(f"h_dimuonMass_DD_OS_FAKE_{uuid.uuid4().hex}")
        DD_OS_FAKE.Multiply(FACTOR_SStoOS)

        DD_OS_FAKE = self.SanityCheck(DD_OS_FAKE)

        self.file_outputV3.cd()
        DD_OS_FAKE.Write("h_FAKE")
        DATAONLY_SS.Write("h_DATAONLY_SS")
        DATAONLY_OS_inv.Write("h_DATAONLY_OS_inv")
        DATAONLY_SS_inv.Write("h_DATAONLY_SS_inv")
        FACTOR_SStoOS.Write("h_FACTOR_SStoOS")



        self.file_outputV3.Close()
        self.file_outputV2.Close()

