import os, ROOT, sys
import uuid
import array
import Config
import SingleHistEngine as SHE

ROOT.TH1.AddDirectory(False)
ROOT.TH1.SetDefaultSumw2()
ROOT.TDirectory.AddDirectory(0);

class PlotRecoGen():

    def Read(self, path):

        obj = self.file_input.Get(path)

        if not obj:
            raise RuntimeError(f"Missing object in input file: {path}")

        obj.SetDirectory(ROOT.nullptr)
        ROOT.SetOwnership(obj, True)
        return obj

    def __init__(self, file_name, output_dir = "./plots/RecoGen"):
        self.file_name = file_name
        self.file_input = ROOT.TFile(self.file_name.replace(".root", "_v2_Merged.root"), "READ")

        self.output_dir = output_dir
        os.makedirs(self.output_dir, exist_ok = True)

        self.mass_bin_edges = [200, 220, 243, 273, 320, 380, 440, 510, 600, 700, 830, 1000, 1500, 4000]
        self.template_1D = ROOT.TH1D("template_1D", "", len(self.mass_bin_edges) - 1, array.array("d", self.mass_bin_edges))

        # level: (directory, histogram name, latex)
        self.levels = {
            "Reco": ("DY", "h_dimuonMass", "DY Reco"),
            "Gen": ("DY_Gen", "h_dimuonMassGen", "DY Gen"),
        }

        self.nJetLatex = ["N_{Jet} = 0", "N_{Jet} = 1", "N_{Jet} #geq 2"]
        self.name_sample = ["down", "up"]

        self.vBasic = {
            "xLog": True,
            "yLog": True,
            "lumi": 137.94,
            "xMin": 200,
            "xMax": 4000,
            "AutoYRange": True,
            "AutoRatioYRange": True,
            "xTitle": "m_{#mu#mu} [GeV]",
            "yTitle": "Events",
            "rTitle": "Ratio",
            "outputPath": "./temp.pdf",
            "latex": [],
            "hist": {},
        }

    def SplitJet(self, hist, iJet):

        nMassBin = len(self.mass_bin_edges) - 1
        returnHist = self.template_1D.Clone(f"{hist.GetName()}_nJet{iJet}_{uuid.uuid4().hex}")

        for idx in range(1, nMassBin + 1):
            flatBin = (nMassBin + 1) * iJet + 1 + idx
            returnHist.SetBinContent(idx, hist.GetBinContent(flatBin))
            returnHist.SetBinError(idx, hist.GetBinError(flatBin))

        return returnHist

    def GetVarName(self, nIter, iTer):

        if nIter == 2:
            return self.name_sample[iTer - 1]
        elif nIter > 2 and nIter < 100:
            return f"Case {iTer}"
        else:
            return f"h_{iTer}"

    def DrawSyst(self, level, syst_dir, nIter):

        dirName, histName, levelLatex = self.levels[level]

        nominal = self.Read(f"{dirName}/Nominal/{histName}")
        variations = [self.Read(f"{dirName}/{syst_dir}/{histName}_{iTer}") for iTer in range(1, nIter + 1)]

        for iJet in range(3):
            vHist = {"Nominal": self.SplitJet(nominal, iJet)}

            for iTer, aHist in enumerate(variations, start = 1):
                vHist[self.GetVarName(nIter, iTer)] = self.SplitJet(aHist, iJet)

            vCase = self.vBasic.copy()
            vCase["hist"] = vHist
            vCase["latex"] = [f"{syst_dir}", levelLatex, self.nJetLatex[iJet]]
            vCase["outputPath"] = f"{self.output_dir}/{level}_{syst_dir}_nJet{iJet}.pdf"

            SHE.GetDiCanvas(vCase)

    def Store(self):

        for level in self.levels.keys():

            for syst_name, syst_val in Config.syst_input_for_merger.items():

                if syst_name == "Nominal":
                    continue

                if syst_val["isCor"]:
                    print(f"[{level}] {syst_name}")
                    self.DrawSyst(level, syst_name, syst_val["Iter"])
                else:
                    for era in Config.eras:
                        print(f"[{level}] {syst_name}_{era}")
                        self.DrawSyst(level, f"{syst_name}_{era}", syst_val["Iter"])

            for era in ["2016", "2017", "2018"]:
                print(f"[{level}] Norm_uncorrelated_{era}")
                self.DrawSyst(level, f"Norm_uncorrelated_{era}", 2)

        self.file_input.Close()
