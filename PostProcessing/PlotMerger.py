import os, ROOT, sys, pickle, argparse
import uuid
import resource
import cmsstyle as CMS
import array
import uuid as uuid
import Config

ROOT.TH1.AddDirectory(False)
ROOT.TH1.SetDefaultSumw2()
ROOT.TDirectory.AddDirectory(0);

class PlotMerger():

    def __init__(self, file_name):

        self.file_name = file_name

        file_name_2016preVFP = file_name.replace(".root", "_v1_Flat_2016_preVFP.root")
        self.file_input_2016preVFP = ROOT.TFile(file_name_2016preVFP, "READ")

        file_name_2016postVFP = file_name.replace(".root", "_v1_Flat_2016_postVFP.root")
        self.file_input_2016postVFP = ROOT.TFile(file_name_2016postVFP, "READ")

        file_name_2017 = file_name.replace(".root", "_v1_Flat_2017.root")
        self.file_input_2017 = ROOT.TFile(file_name_2017, "READ")

        file_name_2018 = file_name.replace(".root", "_v1_Flat_2018.root")
        self.file_input_2018 = ROOT.TFile(file_name_2018, "READ")

        self.file_output_name = file_name.replace(".root", "_v2_Merged.root")

        self.file_output = ROOT.TFile(self.file_output_name, "RECREATE")

    def GetPlots(self, sample, histName, systName, iter, isCorrelated):

        if systName == "Nominal":
        
            aHist = self.file_input_2016preVFP.Get(f"2016_preVFP/{sample}/Nominal/{histName}").Clone(histName + "_merged" + uuid.uuid4().hex)
            aHist.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample}/Nominal/{histName}"))
            aHist.Add(self.file_input_2017.Get(f"2017/{sample}/Nominal/{histName}"))
            aHist.Add(self.file_input_2018.Get(f"2018/{sample}/Nominal/{histName}"))
        
            return aHist
        
        else:

            if isCorrelated:

                # print (f"2016_preVFP/{sample}/{systName}/{histName}_{iter}")

                aHist = self.file_input_2016preVFP.Get(f"2016_preVFP/{sample}/{systName}/{histName}_{iter}").Clone(histName + "_merged" + uuid.uuid4().hex)
                aHist.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample}/{systName}/{histName}_{iter}"))
                aHist.Add(self.file_input_2017.Get(f"2017/{sample}/{systName}/{histName}_{iter}"))
                aHist.Add(self.file_input_2018.Get(f"2018/{sample}/{systName}/{histName}_{iter}"))

                return aHist

            else:

                aHist_2016preVFP = self.file_input_2016preVFP.Get(f"2016_preVFP/{sample}/{systName}/{histName}_{iter}").Clone(histName + "_2016preVFP_merged" + uuid.uuid4().hex)
                aHist_2016preVFP.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample}/Nominal/{histName}"))
                aHist_2016preVFP.Add(self.file_input_2017.Get(f"2017/{sample}/Nominal/{histName}"))
                aHist_2016preVFP.Add(self.file_input_2018.Get(f"2018/{sample}/Nominal/{histName}"))

                aHist_2016postVFP = self.file_input_2016postVFP.Get(f"2016_postVFP/{sample}/{systName}/{histName}_{iter}").Clone(histName + "_2016postVFP_merged" + uuid.uuid4().hex)
                aHist_2016postVFP.Add(self.file_input_2016preVFP.Get(f"2016_preVFP/{sample}/Nominal/{histName}"))
                aHist_2016postVFP.Add(self.file_input_2017.Get(f"2017/{sample}/Nominal/{histName}"))
                aHist_2016postVFP.Add(self.file_input_2018.Get(f"2018/{sample}/Nominal/{histName}"))

                aHist_2017 = self.file_input_2017.Get(f"2017/{sample}/{systName}/{histName}_{iter}").Clone(histName + "_2017_merged" + uuid.uuid4().hex)
                aHist_2017.Add(self.file_input_2016preVFP.Get(f"2016_preVFP/{sample}/Nominal/{histName}"))
                aHist_2017.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample}/Nominal/{histName}"))
                aHist_2017.Add(self.file_input_2018.Get(f"2018/{sample}/Nominal/{histName}"))

                aHist_2018 = self.file_input_2018.Get(f"2018/{sample}/{systName}/{histName}_{iter}").Clone(histName + "_2018_merged" + uuid.uuid4().hex)
                aHist_2018.Add(self.file_input_2016preVFP.Get(f"2016_preVFP/{sample}/Nominal/{histName}"))
                aHist_2018.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample}/Nominal/{histName}"))
                aHist_2018.Add(self.file_input_2017.Get(f"2017/{sample}/Nominal/{histName}"))

                return [aHist_2016preVFP, aHist_2016postVFP, aHist_2017, aHist_2018]

    def GetDir(self, fDir, fName):
        fDirTemp =  fDir.GetDirectory(fName)

        if not fDirTemp:
            fDirTemp = fDir.mkdir(fName)

        if not fDirTemp:
            raise RuntimeError("Cannot create output directory")

        return fDirTemp

    def Store(self):

        for sample_name, sample_list in Config.samples_for_merger.items():
            tDirSample = self.GetDir(self.file_output, sample_name)

            plotName = "h_dimuonMass"
            outputName = "h_dimuonMass"
            
            if sample_name == "DY_Gen": 
                plotName = "h_dimuonMassGen"
                outputName = "h_dimuonMassGen"
            
            if sample_name == "DY_Fake": 
                plotName = "h_dimuonMassFake"
                outputName = "h_dimuonMassFake"
            
            if sample_name == "ResponseMatrix": 
                plotName = "h_ResponseMatrix"
                outputName = "h_ResponseMatrix"


            for syst_name, syst_val in Config.syst_input_for_merger.items():

                rss_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024
                print(f"Processing: {sample_name} - {syst_name}, RSS: {rss_gb:.2f} GB")


                # if syst_name.find("Norm_") != -1 and sample_name == "DY_Gen":
                #     plotName = "dimuonMassGen"
                # elif sample_name == "DY_Gen":
                #     plotName = "h_dimuonMassGen"


                # if syst_name.find("Norm_") != -1 and sample_name == "DY_Fake":
                #     plotName = "dimuonMassFake"
                # elif sample_name == "DY_Fake":
                #     plotName = "h_dimuonMassFake"

                if syst_name == "Nominal":

                    tDirSample.cd()
                    
                    aHist = self.GetPlots(sample_name, plotName, syst_name, 1, False)

                    tDirNominal = self.GetDir(tDirSample, "Nominal")
                    tDirNominal.cd()
                    aHist.Write(plotName)

                else:
                    if sample_name == "Data":
                        continue

                    if not syst_val["isCor"]:

                        tDirSyst_2016preVFP = self.GetDir(tDirSample, f"{syst_name}_2016_preVFP")
                        tDirSyst_2016postVFP = self.GetDir(tDirSample, f"{syst_name}_2016_postVFP")
                        tDirSyst_2017 = self.GetDir(tDirSample, f"{syst_name}_2017")
                        tDirSyst_2018 = self.GetDir(tDirSample, f"{syst_name}_2018")

                        for iTer in range(1, syst_val["Iter"] + 1):

                            aHist = self.GetPlots(sample_name, plotName, syst_name, iTer, False)
                            
                            tDirSyst_2016preVFP.cd()
                            aHist[0].Write(f"{outputName}_{iTer}")

                            tDirSyst_2016postVFP.cd()
                            aHist[1].Write(f"{outputName}_{iTer}")

                            tDirSyst_2017.cd()
                            aHist[2].Write(f"{outputName}_{iTer}")

                            tDirSyst_2018.cd()
                            aHist[3].Write(f"{outputName}_{iTer}")

                    else:
                        tDirSyst = self.GetDir(tDirSample, f"{syst_name}")

                        for iTer in range(1, syst_val["Iter"] + 1):
                            aHist = self.GetPlots(sample_name, plotName, syst_name, iTer, True)
                            tDirSyst.cd()
                            aHist.Write(f"{outputName}_{iTer}")


        for sample_name, sample_list in Config.samples_for_merger.items():

            if sample_name == "Data":
                continue

            rss_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024
            print(f"Processing: {sample_name} - Norm_uncorrelated, RSS: {rss_gb:.2f} GB")

            tDirSample = self.GetDir(self.file_output, sample_name)

            plotName = "h_dimuonMass"
            outputName = "h_dimuonMass"
            
            if sample_name == "DY_Gen": 
                plotName = "h_dimuonMassGen"
                outputName = "h_dimuonMassGen"
            
            if sample_name == "DY_Fake": 
                plotName = "h_dimuonMassFake"
                outputName = "h_dimuonMassFake"
            
            if sample_name == "ResponseMatrix": 
                plotName = "h_ResponseMatrix"
                outputName = "h_ResponseMatrix"

            
            tDirSyst_2016 = self.GetDir(tDirSample, f"Norm_uncorrelated_2016")
            tDirSyst_2017 = self.GetDir(tDirSample, f"Norm_uncorrelated_2017")
            tDirSyst_2018 = self.GetDir(tDirSample, f"Norm_uncorrelated_2018")

            for iter in range(1, 3):

                aHist_2016 = self.file_input_2016preVFP.Get(f"2016_preVFP/{sample_name}/Norm_uncorrelated/{plotName}_{iter}").Clone(plotName + "_2016_merged" + uuid.uuid4().hex)
                aHist_2016.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample_name}/Norm_uncorrelated/{plotName}_{iter}"))
                aHist_2016.Add(self.file_input_2017.Get(f"2017/{sample_name}/Nominal/{outputName}"))
                aHist_2016.Add(self.file_input_2018.Get(f"2018/{sample_name}/Nominal/{outputName}"))

                tDirSyst_2016.cd()
                aHist_2016.Write(f"{outputName}_{iter}")

                aHist_2017 = self.file_input_2017.Get(f"2017/{sample_name}/Norm_uncorrelated/{plotName}_{iter}").Clone(plotName + "_2017_merged" + uuid.uuid4().hex)
                aHist_2017.Add(self.file_input_2016preVFP.Get(f"2016_preVFP/{sample_name}/Nominal/{outputName}"))
                aHist_2017.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample_name}/Nominal/{outputName}"))
                aHist_2017.Add(self.file_input_2018.Get(f"2018/{sample_name}/Nominal/{outputName}"))

                tDirSyst_2017.cd()
                aHist_2017.Write(f"{outputName}_{iter}")

                aHist_2018 = self.file_input_2018.Get(f"2018/{sample_name}/Norm_uncorrelated/{plotName}_{iter}").Clone(plotName + "_2018_merged" + uuid.uuid4().hex)
                aHist_2018.Add(self.file_input_2016preVFP.Get(f"2016_preVFP/{sample_name}/Nominal/{outputName}"))
                aHist_2018.Add(self.file_input_2016postVFP.Get(f"2016_postVFP/{sample_name}/Nominal/{outputName}"))
                aHist_2018.Add(self.file_input_2017.Get(f"2017/{sample_name}/Nominal/{outputName}"))

                tDirSyst_2018.cd()
                aHist_2018.Write(f"{outputName}_{iter}")

        self.file_input_2016preVFP.Close()
        self.file_input_2016postVFP.Close()
        self.file_input_2017.Close()
        self.file_input_2018.Close()
        self.file_output.Close()
