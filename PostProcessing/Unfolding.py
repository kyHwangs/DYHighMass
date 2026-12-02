import os, ROOT, sys, pickle, argparse
import uuid
import cmsstyle as CMS
import array
import uuid as uuid
import Config

ROOT.TH1.AddDirectory(False)
ROOT.TH1.SetDefaultSumw2()
ROOT.TDirectory.AddDirectory(0);

class Unfolding():

    def __init__(self, file_name):


        self.file_name = file_name
        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v2_Merged.root"), "READ")
        self.file_output = ROOT.TFile(self.file_name.replace(".root", "_v3_Unfolded.root"), "RECREATE")

        self.fake_file = ROOT.TFile("./root/DD_BKG.root", "READ")
        self.fake_hist = self.fake_file.Get("h_FAKE")
        self.emu_hist = self.fake_file.Get("h_TTTWWW")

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

    def DoUnfolding(self, hist_data, hist_mc, hist_response, hist_fake, is_nominal = False):

        ############################################################
        # ERegMode
        # kRegModeNone : regularization 없음
        # kRegModeSize : 결과값 크기 자체를 억제 (0차 미분)
        # kRegModeDerivative : 인접 bin 간 1차 미분 억제
        # kRegModeCurvature : 인접 bin 간 2차 미분(곡률) 억제
        # kRegModeMixed : 사용자가 직접 regularization 조건을 추가할 때 사용
        # -----------------------------------------------------------
        # EConstraint
        # kEConstraintNone : 전체 이벤트 수 보존 안 함
        # kEConstraintArea : 전체 적분이 입력 데이터와 일치하도록 강제
        # -----------------------------------------------------------
        # EDensityMode
        # kDensityModeNone : bin 폭 보정 없음
        # kDensityModeBinWidth : bin 폭으로 나눈 밀도 기준으로 regularization
        # kDensityModeUser : 사용자 정의 밀도 factor 사용
        # kDensityModeBinWidthAndUser : bin 폭 + 사용자 정의 factor 동시 적용
        ############################################################

        regMode = ROOT.TUnfold.kRegModeNone
        constraint = ROOT.TUnfold.kEConstraintNone
        densityMode = ROOT.TUnfoldDensity.kDensityModeNone

        unfold = ROOT.TUnfoldDensity(
            hist_response,
            ROOT.TUnfold.kHistMapOutputVert,  # truth on vertical (Y) axis
            regMode,
            constraint,
            densityMode,
        )

        if unfold.SetInput(hist_data) >= 10000:
            print("WARNING: input data badly constrained by response matrix")

        unfold.SubtractBackground(hist_mc, "Bkg", 1.0, 0.0)
        unfold.SubtractBackground(hist_fake, "Fake", 1.0, 0.0)

        unfold.DoUnfold(0.0)

        hUnfolded = unfold.GetOutput("hUnfolded")
        # hFoldedBack = unfold.GetFoldedOutput("hFoldedBack")
        # hEmatTot = unfold.GetEmatrixTotal("hEmatTot")
        # hRhoIJ = unfold.GetRhoIJtotal("hRhoIJ")

        hUnfolded.SetName(f"hUnfolded_{uuid.uuid4().hex}")
        # hFoldedBack.SetName("FoldedBack_Run2")
        # hEmatTot.SetName("EmatTot_Run2")
        # hRhoIJ.SetName("RhoIJ_Run2")

        if not is_nominal:
            return hUnfolded

        tag = uuid.uuid4().hex
        data_cov = unfold.GetEmatrixInput(f"cov_data_{tag}")
        dymc_cov = unfold.GetEmatrixSysUncorr(f"cov_DYMC_{tag}")
        bkg_cov  = unfold.GetEmatrixSysBackgroundUncorr("Bkg", f"cov_bkg_{tag}")
        fake_cov = unfold.GetEmatrixSysBackgroundUncorr("Fake", f"cov_fake_{tag}")

        mc_cov = dymc_cov.Clone(f"cov_MC_{tag}")
        mc_cov.Add(bkg_cov)
        mc_cov.Add(fake_cov)

        # covariance diagonal is a variance: sigma_i = sqrt(V_ii)
        hStatData = hUnfolded.Clone(f"hStatData_{tag}")
        hStatMC = hUnfolded.Clone(f"hStatMC_{tag}")
        hStatData.Reset("ICESM")
        hStatMC.Reset("ICESM")

        for idx in range(1, hUnfolded.GetNbinsX() + 1):
            hStatData.SetBinContent(idx, max(data_cov.GetBinContent(idx, idx), 0.) ** 0.5)
            hStatMC.SetBinContent(idx, max(mc_cov.GetBinContent(idx, idx), 0.) ** 0.5)

        return hUnfolded, hStatData, hStatMC


    def CheckTotalRunNumber(self):
        total_run_number = 0
        for syst_name, syst_val in Config.syst_input_for_merger.items():
            if syst_val["isCor"]:
                total_run_number += syst_val["Iter"]
            else:
                total_run_number += 4 * syst_val["Iter"]
        
        
        return total_run_number

    def SplitJet(self, hist):

        mass_bin_edges = [200, 220, 243, 273, 320, 380, 440, 510, 600, 700, 830, 1000, 1500, 4000]
        template_1D_Jet = ROOT.TH1D("template_1D_Jet", "", len(mass_bin_edges) - 1, array.array("d", mass_bin_edges))
        
        nJet0 = template_1D_Jet.Clone(f"nJet0_{uuid.uuid4().hex}")
        nJet1 = template_1D_Jet.Clone(f"nJet1_{uuid.uuid4().hex}")
        nJet2 = template_1D_Jet.Clone(f"nJet2_{uuid.uuid4().hex}")

        for i in range(2, 15):
            nJet0.SetBinContent(i - 1, hist.GetBinContent(i))
            nJet0.SetBinError(i - 1, hist.GetBinError(i))
            
            nJet1.SetBinContent(i - 1, hist.GetBinContent(i + 14))
            nJet1.SetBinError(i - 1, hist.GetBinError(i + 14))
            
            nJet2.SetBinContent(i - 1, hist.GetBinContent(i + 28))
            nJet2.SetBinError(i - 1, hist.GetBinError(i + 28))

        return nJet0, nJet1, nJet2

    def Store(self):

        current_run = 0
        total_run_number = self.CheckTotalRunNumber()

        for syst_name, syst_val in Config.syst_input_for_merger.items():

            if syst_name == "Nominal":

                tDir = self.GetDir(self.file_output, syst_name)

                current_run += 1
                print(f"[{current_run}/{total_run_number}] {syst_name}")

                aHist_TotalMC = self.Read(f"DY_tautau/Nominal/h_dimuonMass")
                aHist_TotalMC.Add(self.Read(f"WZ/Nominal/h_dimuonMass"))
                aHist_TotalMC.Add(self.Read(f"ZZ/Nominal/h_dimuonMass"))
                aHist_TotalMC.Add(self.Read(f"GG/Nominal/h_dimuonMass"))
                aHist_TotalMC.Add(self.fake_hist)
                aHist_TotalMC.Add(self.emu_hist)

                aHist_Data = self.Read(f"Data/Nominal/h_dimuonMass")

                aHist_Response = self.Read(f"ResponseMatrix/Nominal/h_ResponseMatrix")

                aHist_Fake = self.Read(f"DY_Fake/Nominal/h_dimuonMassFake")

                # def DoUnfolding(self, hist_data, hist_mc, hist_response, hist_fake):
                aHist_Unfolded, aHist_StatData, aHist_StatMC = self.DoUnfolding(aHist_Data, aHist_TotalMC, aHist_Response, aHist_Fake, True)

                aHist_StatData.Divide(aHist_Unfolded)
                aHist_StatMC.Divide(aHist_Unfolded)

                aHist_StatData_nJet0, aHist_StatData_nJet1, aHist_StatData_nJet2 = self.SplitJet(aHist_StatData)
                aHist_StatMC_nJet0, aHist_StatMC_nJet1, aHist_StatMC_nJet2 = self.SplitJet(aHist_StatMC)

                tDir.cd()
                aHist_Unfolded.Write(f"hUnfolded")

                tmpFile = ROOT.TFile(f"./root/Nominal_Unc.root", "RECREATE")
                tmpFile.cd()
                aHist_StatData_nJet0.Write(f"hStatData_nJet0")
                aHist_StatData_nJet1.Write(f"hStatData_nJet1")
                aHist_StatData_nJet2.Write(f"hStatData_nJet2")
                aHist_StatMC_nJet0.Write(f"hStatMC_nJet0")
                aHist_StatMC_nJet1.Write(f"hStatMC_nJet1")
                aHist_StatMC_nJet2.Write(f"hStatMC_nJet2")
                tmpFile.Close()
                

            else: 

                if not syst_val["isCor"]:

                    for iTer in range(1, syst_val["Iter"] + 1):
                        for era in ["2016_preVFP", "2016_postVFP", "2017", "2018"]:

                            tDir = self.GetDir(self.file_output, f"{syst_name}_{era}")
                            
                            current_run += 1
                            print(f"[{current_run}/{total_run_number}] {syst_name} {era} {iTer}")

                            aHist_TotalMC = self.Read(f"DY_tautau/{syst_name}_{era}/h_dimuonMass_{iTer}")
                            aHist_TotalMC.Add(self.Read(f"WZ/{syst_name}_{era}/h_dimuonMass_{iTer}"))
                            aHist_TotalMC.Add(self.Read(f"ZZ/{syst_name}_{era}/h_dimuonMass_{iTer}"))
                            aHist_TotalMC.Add(self.Read(f"GG/{syst_name}_{era}/h_dimuonMass_{iTer}"))
                            aHist_TotalMC.Add(self.fake_hist)
                            aHist_TotalMC.Add(self.emu_hist)

                            aHist_Data = self.Read(f"Data/Nominal/h_dimuonMass")

                            aHist_Response = self.Read(f"ResponseMatrix/{syst_name}_{era}/h_ResponseMatrix_{iTer}")

                            aHist_Fake = self.Read(f"DY_Fake/{syst_name}_{era}/h_dimuonMassFake_{iTer}")

                            aHist_Unfolded = self.DoUnfolding(aHist_Data, aHist_TotalMC, aHist_Response, aHist_Fake)

                            tDir.cd()
                            aHist_Unfolded.Write(f"hUnfolded_{iTer}")

                else: 
                    for iTer in range(1, syst_val["Iter"] + 1):

                        tDir = self.GetDir(self.file_output, f"{syst_name}")
                            
                        current_run += 1
                        print(f"[{current_run}/{total_run_number}] {syst_name} {iTer}")

                        aHist_TotalMC = self.Read(f"DY_tautau/{syst_name}/h_dimuonMass_{iTer}")
                        aHist_TotalMC.Add(self.Read(f"WZ/{syst_name}/h_dimuonMass_{iTer}"))
                        aHist_TotalMC.Add(self.Read(f"ZZ/{syst_name}/h_dimuonMass_{iTer}"))
                        aHist_TotalMC.Add(self.Read(f"GG/{syst_name}/h_dimuonMass_{iTer}"))
                        aHist_TotalMC.Add(self.fake_hist)
                        aHist_TotalMC.Add(self.emu_hist)

                        aHist_Data = self.Read(f"Data/Nominal/h_dimuonMass")

                        aHist_Response = self.Read(f"ResponseMatrix/{syst_name}/h_ResponseMatrix_{iTer}")

                        aHist_Fake = self.Read(f"DY_Fake/{syst_name}/h_dimuonMassFake_{iTer}")

                        aHist_Unfolded = self.DoUnfolding(aHist_Data, aHist_TotalMC, aHist_Response, aHist_Fake)

                        tDir.cd()
                        aHist_Unfolded.Write(f"hUnfolded_{iTer}")


        for era in ["2016", "2017", "2018"]:
            for iTer in range(1, 3):


                tDir = self.GetDir(self.file_output, f"Norm_uncorrelated_{era}")

                aHist_TotalMC = self.Read(f"DY_tautau/Norm_uncorrelated_{era}/h_dimuonMass_{iTer}")
                aHist_TotalMC.Add(self.Read(f"WZ/Norm_uncorrelated_{era}/h_dimuonMass_{iTer}"))
                aHist_TotalMC.Add(self.Read(f"ZZ/Norm_uncorrelated_{era}/h_dimuonMass_{iTer}"))
                aHist_TotalMC.Add(self.Read(f"GG/Norm_uncorrelated_{era}/h_dimuonMass_{iTer}"))
                aHist_TotalMC.Add(self.fake_hist)
                aHist_TotalMC.Add(self.emu_hist)

                aHist_Data = self.Read(f"Data/Nominal/h_dimuonMass")

                aHist_Response = self.Read(f"ResponseMatrix/Norm_uncorrelated_{era}/h_ResponseMatrix_{iTer}")

                aHist_Fake = self.Read(f"DY_Fake/Norm_uncorrelated_{era}/h_dimuonMassFake_{iTer}")

                aHist_Unfolded = self.DoUnfolding(aHist_Data, aHist_TotalMC, aHist_Response, aHist_Fake)

                tDir.cd()
                aHist_Unfolded.Write(f"hUnfolded_{iTer}")




        self.file_input.Close()
        self.file_output.Close()
        self.fake_file.Close()
