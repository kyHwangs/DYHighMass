import os, ROOT, sys
import uuid
import cmsstyle as CMS
import SingleHistEngine as SHE

ROOT.TH1.AddDirectory(False)
ROOT.TH1.SetDefaultSumw2()
ROOT.TDirectory.AddDirectory(0);

class PlotUnfolded():

    def Read(self, tFile, path):

        obj = tFile.Get(path)

        if not obj:
            raise RuntimeError(f"Missing object in {tFile.GetName()}: {path}")

        obj.SetDirectory(ROOT.nullptr)
        ROOT.SetOwnership(obj, True)
        return obj

    def __init__(self, file_name, output_dir = "./plots"):
        self.file_name = file_name
        self.file_flat = ROOT.TFile(self.file_name.replace(".root", "_v3_UnfoldedFlat.root"), "READ")
        self.file_syst = ROOT.TFile(self.file_name.replace(".root", "_v4_Systematic.root"), "READ")
        self.file_stat = ROOT.TFile("./root/Nominal_Unc.root", "READ")

        self.output_dir = output_dir
        os.makedirs(self.output_dir, exist_ok = True)

        self.nJetLatex = ["N_{Jet} = 0", "N_{Jet} = 1", "N_{Jet} #geq 2"]

        self.lumi = 137.94
        self.xMin = 200
        self.xMax = 4000

    def MakeBand(self, hRef, lRelUnc, name):
        # band centered at 1, half width = quadrature sum of the relative uncertainties
        hBand = hRef.Clone(f"{name}_{uuid.uuid4().hex}")
        hBand.Reset("ICESM")

        for idx in range(1, hBand.GetNbinsX() + 1):
            hBand.SetBinContent(idx, 1.)
            hBand.SetBinError(idx, sum(h.GetBinContent(idx) ** 2 for h in lRelUnc) ** 0.5)

        return hBand

    def GetRatioRange(self, lHist):

        residual = 0
        for hist in lHist:
            for idx in range(1, hist.GetNbinsX() + 1):
                residual = max(residual, abs(hist.GetBinContent(idx) + hist.GetBinError(idx) - 1), abs(hist.GetBinContent(idx) - hist.GetBinError(idx) - 1))

        residual = min(max(residual * 1.1, 0.05), 0.6)
        return 1 - residual, 1 + residual

    def Draw(self, iJet):

        tJetStr = f"nJet{iJet}"

        hData = self.Read(self.file_flat, f"Nominal/{tJetStr}/hUnfolded")
        hGen = self.Read(self.file_flat, f"DY_Gen/{tJetStr}/h_dimuonMassGen")

        hStatData = self.Read(self.file_stat, f"hStatData_{tJetStr}")
        hStatMC = self.Read(self.file_stat, f"hStatMC_{tJetStr}")
        hSyst = self.Read(self.file_syst, f"Total/h_Uncertainty_{tJetStr}")

        # data points carry the data statistical uncertainty
        for idx in range(1, hData.GetNbinsX() + 1):
            hData.SetBinError(idx, hData.GetBinContent(idx) * hStatData.GetBinContent(idx))

        # ratio = Dressed Level / Data_unfolded, error = Dressed Level stat. only
        hRatio = hGen.Clone(f"hRatio_{uuid.uuid4().hex}")
        for idx in range(1, hRatio.GetNbinsX() + 1):
            gen, data = hGen.GetBinContent(idx), hData.GetBinContent(idx)
            ratio = gen / data if data != 0 else 0
            relErr = hGen.GetBinError(idx) / gen if gen != 0 else 0
            hRatio.SetBinContent(idx, ratio)
            hRatio.SetBinError(idx, ratio * relErr)

        hBandStat = self.MakeBand(hData, [hSyst], "hBandStat")
        hBandTotal = self.MakeBand(hData, [hStatData, hSyst, hStatMC], "hBandTotal")

        yMin, yMax = SHE.MakingUpperPadYRange({"data": hData, "gen": hGen}, self.xMin, self.xMax, True)
        rMin, rMax = self.GetRatioRange([hRatio, hBandTotal])

        CMS.SetExtraText("Private Work")
        CMS.SetEnergy("13")
        CMS.SetLumi(self.lumi)

        fCanvs = CMS.cmsDiCanvas(
            f"fCanv_Unfolded_{tJetStr}_{uuid.uuid4().hex}",
            self.xMin - 10,
            self.xMax + 400,
            yMin,
            yMax,
            rMin,
            rMax,
            "m_{#mu#mu} [GeV]",
            "d#sigma/dm_{#mu#mu} [fb/GeV]",
            "Pred. / Obs.",
            square = CMS.kSquare,
            extraSpace = 0.1,
            iPos = 11,
        )

        # upper pad
        fPadUpper = fCanvs.cd(1)
        fPadUpper.SetLogx(True)
        fPadUpper.SetLogy(True)

        CMS.cmsDraw(hGen, "PE", mcolor = ROOT.kRed, lwidth = 2, fstyle = 0)
        CMS.cmsDraw(hData, "PE", mcolor = ROOT.kBlack)

        SHE.SetMoreLogXLabels(fPadUpper)
        fPadUpper.Update()

        l, r = fPadUpper.GetLeftMargin(), fPadUpper.GetRightMargin()
        t, b = fPadUpper.GetTopMargin(), fPadUpper.GetBottomMargin()
        xRight = 1 - r - 0.03
        xLeft = l + 0.04

        fLegend, yLegBottom = SHE.MakeLegend(xRight - 0.28, xRight, 1 - t - 0.03, 2, 0.05, 0.065, 1)
        fLegend.AddEntry(hData, "Observed", "pe")
        fLegend.AddEntry(hGen, "MiNNLO_{PS}", "pe")

        lLatex = []
        lLatexText = [("Z/#gamma^{*} #rightarrow #mu#mu", 42, 0.07), (f"Fiducial Phase Space, {self.nJetLatex[iJet]}", 42, 0.05)]
        yText = b + 0.04
        for text, font, size in reversed(lLatexText):
            latex = ROOT.TLatex()
            latex.SetNDC(True)
            latex.SetTextFont(font)
            latex.SetTextSize(size)
            latex.SetTextAlign(11)
            latex.DrawLatexNDC(xLeft, yText, text)
            lLatex.append(latex)
            yText += size + 0.015

        ceilings = [
            (l, l + 0.30, 1 - t - 0.20),
            (xRight - 0.28, xRight, yLegBottom - 0.02),
        ]
        floors = [(xLeft, xLeft + 0.40, yText + 0.01)]
        SHE.AdjustFrameRange(fPadUpper, {"data": hData, "gen": hGen}, ceilings, floors, True)

        fPadUpper.RedrawAxis()

        # ratio pad
        fPadLower = fCanvs.cd(2)
        fPadLower.SetLogx(True)

        colorTotal = ROOT.TColor.GetColor("#ffd966")
        colorStat = ROOT.TColor.GetColor("#5790fc")
        CMS.cmsDraw(hBandTotal, "E2", marker = 0, mcolor = colorTotal, fcolor = colorTotal, fstyle = 1001)
        CMS.cmsDraw(hBandStat, "E2", marker = 0, mcolor = colorStat, fcolor = colorStat, fstyle = 1001)

        ref_line = ROOT.TLine(self.xMin, 1, self.xMax, 1)
        CMS.cmsDrawLine(ref_line, lcolor = ROOT.kBlack, lstyle = ROOT.kDashed)

        CMS.cmsDraw(hRatio, "PE", mcolor = ROOT.kRed)

        fLegendRatio = CMS.cmsLeg(xLeft, 0.77, xLeft + 0.4, 0.90, textSize = 0.08, textFont = 42, columns = 2)
        fLegendRatio.AddEntry(hBandStat, "Syst.", "f")
        fLegendRatio.AddEntry(hBandTotal, "Stat. #oplus Syst.", "f")

        CMS.GetcmsCanvasHist(fPadLower).GetYaxis().SetNdivisions(505)
        SHE.SetMoreLogXLabels(fPadLower)
        fPadLower.RedrawAxis()

        CMS.SaveCanvas(fCanvs, f"{self.output_dir}/Unfolded_{tJetStr}.pdf")

    def Store(self):

        for iJet in range(3):
            self.Draw(iJet)

        self.file_flat.Close()
        self.file_syst.Close()
        self.file_stat.Close()
