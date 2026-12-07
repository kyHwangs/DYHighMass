import os, ROOT, sys, pickle, argparse
import uuid
import numpy as np
import cmsstyle as CMS
import array
import ctypes

ROOT.gROOT.SetBatch(True)

def SetMoreLogXLabels(pad):
    for obj in pad.GetListOfPrimitives():
        if obj.InheritsFrom("TH1"):
            obj.GetXaxis().SetMoreLogLabels(True)
            obj.GetXaxis().SetNoExponent(True)
            break

    pad.Modified()
    pad.Update()

def SetError0(hist):
    for bin in range(1, hist.GetNbinsX() + 1):
        hist.SetBinError(bin, 1e-6)

    return hist

def MakingRatio(hDict, hRef):
    hTargets = {}

    for hTargetName, hTargetObject in list(hDict.items()):
        if hTargetName == "Nominal" or hTargetName == "Total" or hTargetName == "MC Stat." or hTargetName == "Data Stat.":
            continue
        
        hRatio = hTargetObject.Clone(
            f"{hTargetName}_ratioToRef"
        )
        hRatio.Divide(hRef)

        hRatio = SetError0(hRatio)

        hTargets[hTargetName] = {
            "object": hTargetObject,
            "ratioToRef": hRatio,
        }

    return hTargets

def MakingUpperPadYRange(hDict, xMin, xMax, logy = False):

    yMin = None
    yMax = None

    for name, hist in hDict.items():
        for bin in range(1, hist.GetNbinsX() + 1):
            
            if hist.GetBinCenter(bin) < xMin or hist.GetBinCenter(bin) > xMax:
                continue
            
            binContent = hist.GetBinContent(bin)
            if logy and binContent <= 0:
                continue
            if yMin is None or binContent < yMin:
                yMin = binContent
            if yMax is None or binContent > yMax:
                yMax = binContent

    if yMin is None or yMax is None:
        raise ValueError(f"No histogram bins found in x range [{xMin}, {xMax}]")

    if logy:
        if yMin is None or yMin <= 0 : yMin = 1e-3
        else: yMin = yMin * 0.3
        yMax = yMax * 2
    else:
        if yMin <= 0 : yMin = 0
        else: yMin = yMin * 0.9
        yMax = yMax * 1.5

    return yMin, yMax

def MakingRatioPadYRange(hDict, xMin, xMax):

    rRasidual = 0

    for name, target in hDict.items():
        hTargetObject = target["object"]
        hRatioObject = target["ratioToRef"]

        for bin in range(1, hTargetObject.GetNbinsX() + 1):
            if hTargetObject.GetBinCenter(bin) < xMin or hTargetObject.GetBinCenter(bin) > xMax:
                continue
            
            if abs(1 - hRatioObject.GetBinContent(bin)) > rRasidual:
                rRasidual = abs(1 - hRatioObject.GetBinContent(bin))
    
    if rRasidual <= 0 or rRasidual > 0.5:
        rRasidual = 0.5

    else: 
        # below ~0.5% the ratio labels (e.g. 1.0005) get too long and collide with the axis title
        rRasidual = max(rRasidual * 1.1, 0.006)

    return 1 - rRasidual, 1 + rRasidual

def FrameXToNDC(pad, x):

    l, r = pad.GetLeftMargin(), pad.GetRightMargin()
    return l + (pad.XtoPad(x) - pad.GetUxmin()) / (pad.GetUxmax() - pad.GetUxmin()) * (1 - l - r)

def ToFrameFraction(value, yMin, yMax, logy):

    if logy:
        return (ROOT.TMath.Log10(value) - ROOT.TMath.Log10(yMin)) / (ROOT.TMath.Log10(yMax) - ROOT.TMath.Log10(yMin))
    return (value - yMin) / (yMax - yMin)

def AdjustFrameRange(pad, hDict, ceilings, floors, logy):
    # ceilings / floors: [(x1NDC, x2NDC, yNDC)], data inside [x1, x2] must stay below / above yNDC

    pad.Update()
    frame = CMS.GetcmsCanvasHist(pad)
    yMin, yMax = frame.GetMinimum(), frame.GetMaximum()

    b, t = pad.GetBottomMargin(), pad.GetTopMargin()
    toFrac = lambda yNDC: (yNDC - b) / (1 - t - b)

    points = []
    for hist in hDict.values():
        for idx in range(1, hist.GetNbinsX() + 1):
            value = hist.GetBinContent(idx)
            if logy and value <= 0:
                continue
            x1 = FrameXToNDC(pad, max(hist.GetBinLowEdge(idx), pad.PadtoX(pad.GetUxmin())))
            x2 = FrameXToNDC(pad, min(hist.GetBinLowEdge(idx + 1), pad.PadtoX(pad.GetUxmax())))
            points.append((x1, x2, value))

    tr = (lambda v: ROOT.TMath.Log10(v)) if logy else (lambda v: v)
    inv = (lambda v: 10 ** v) if logy else (lambda v: v)

    lo, hi = tr(yMin), tr(yMax)
    for _ in range(5):
        for (rx1, rx2, ry) in ceilings:
            f = toFrac(ry)
            for (x1, x2, value) in points:
                if x2 > rx1 and x1 < rx2 and f > 0:
                    hi = max(hi, lo + (tr(value) - lo) / f)
        for (rx1, rx2, ry) in floors:
            g = toFrac(ry)
            for (x1, x2, value) in points:
                if x2 > rx1 and x1 < rx2 and g < 1:
                    lo = min(lo, (tr(value) - g * hi) / (1 - g))

    if not logy and yMin >= 0:
        lo = max(lo, 0)

    frame.SetMinimum(inv(lo))
    frame.SetMaximum(inv(hi))
    pad.Modified()
    pad.Update()

def DrawFittedLatex(pad, text, x, y, size, align, maxWidthNDC):

    pad.cd()
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(42)
    latex.SetTextAlign(align)

    padWidthPx = pad.GetWw() * pad.GetAbsWNDC()
    w, h = ctypes.c_uint(0), ctypes.c_uint(0)
    while True:
        latex.SetTextSize(size)
        probe = ROOT.TLatex(0, 0, text)
        probe.SetTextFont(42)
        probe.SetTextSize(size)
        probe.GetBoundingBox(w, h)
        if w.value / padWidthPx <= maxWidthNDC or size < 0.02:
            break
        size *= 0.95

    latex.DrawLatexNDC(x, y, text)
    return latex, w.value / padWidthPx

def MakeLegend(x1, x2, yTop, nEntries, textSize, rowHeight, nColumns):

    nRows = (nEntries + nColumns - 1) // nColumns
    yBottom = yTop - nRows * rowHeight
    fLegend = CMS.cmsLeg(x1, yBottom, x2, yTop, textSize = textSize, textFont = 42)
    fLegend.SetNColumns(nColumns)
    return fLegend, yBottom


def GetSingleCanvas(var):

    CMS.SetExtraText("Private Work")
    CMS.SetEnergy("13")
    CMS.SetLumi(var["lumi"])

    hLatex = var["latex"]
    hHist = var["hist"]
    hAdditionalHist = var.get("AdditionalHist", {})

    if len(hHist) < 2:
        raise ValueError("var['hist'] must contain a reference and at least one target histogram")

    hRefName = "Nominal"
    if "Nominal" not in hHist.keys():
        hRefName = "Total"
    
    fOutputPath = var.get("outputPath", "./temp.pdf")

    xLog = var.get("xLog", False)
    yLog = var.get("yLog", False)
    
    xMin = var.get("xMin", 200)
    xMax = var.get("xMax", 4000)
    
    yMin = 1e-3 if yLog and var.get("yMin", 0) == 0 else var.get("yMin", 0)
    yMax = var.get("yMax", hHist[hRefName].GetBinContent(2) * 1.5)

    # yRangeMode: "hist" (all entries of var["hist"]), "ref" (reference only), "all" (+ AdditionalHist)
    yRangeMode = var.get("yRangeMode", "hist")
    if yRangeMode == "ref":
        hRangeHist = {hRefName: hHist[hRefName]}
    elif yRangeMode == "all":
        hRangeHist = {**hHist, **hAdditionalHist}
    else:
        hRangeHist = dict(hHist)

    if var.get("AutoYRange", False):
        yMin, yMax = MakingUpperPadYRange(hRangeHist, xMin, xMax, yLog)
        if yRangeMode == "ref" and not yLog:
            yMin = 0

    xTitle = var.get("xTitle", "M(#mu#mu) [GeV]")
    yTitle = var.get("yTitle", "Events")

    fCanvs = CMS.cmsCanvas(
        f"fCanv_{hRefName}_{uuid.uuid4()}",
        xMin - 10,
        xMax + 400,
        yMin,
        yMax,
        xTitle,
        yTitle,
        square = True,
        extraSpace = 0.05,
        iPos = 11,
        yTitOffset = 1.25
    )

    if xLog: 
        fCanvs.SetLogx(True)
    
    if yLog: 
        fCanvs.SetLogy(True)

    fCanvs.cd()

    lEntries = []

    idx = 0
    for hHistName, hHistObject in hHist.items():

        if hHistName == hRefName:
            continue


        if hLatex[0] == "Total Unc." or hLatex[0] == "Jet Energy Scale":
            CMS.cmsDraw(hHistObject, "lp", mcolor=ROOT.TColor.GetColor(CMS.petroff_11[idx]), fstyle = 0)
            idx += 1
            lEntries.append((hHistObject, hHistName))

        else:
            if len(hHist) >= 13:
                CMS.cmsDraw(hHistObject, "lp", mcolor=ROOT.kGray, lstyle=ROOT.kDashed, fstyle = 0)

            elif len(hHist) <= 7:
                CMS.cmsDraw(hHistObject, "lp", mcolor=ROOT.TColor.GetColor(CMS.petroff_6[idx]), fstyle = 0)
                idx += 1
                lEntries.append((hHistObject, hHistName))
        
            elif len(hHist) > 7 and len(hHist) < 12:
                CMS.cmsDraw(hHistObject, "lp", mcolor=ROOT.TColor.GetColor(CMS.petroff_10[idx]), fstyle = 0)
                idx += 1
                lEntries.append((hHistObject, hHistName))
        


    CMS.cmsDraw(hHist[hRefName], "lp", mcolor=ROOT.kBlack, lwidth = 2, fstyle = 0)
    lEntries.append((hHist[hRefName], hRefName))

    hAdditionalDrawn = []
    if len(hAdditionalHist) == 2:
        color_list = [ROOT.kRed, ROOT.kBlue]
        for idx, (hAdditionalHistName, hAdditionalHistObject) in enumerate(hAdditionalHist.items()):
            # any non-zero bin error makes THistPainter draw in error-bar mode instead of "lp"
            hAdditionalHistObject = hAdditionalHistObject.Clone(f"{hAdditionalHistObject.GetName()}_{uuid.uuid4().hex}")
            for iBin in range(0, hAdditionalHistObject.GetNbinsX() + 2):
                hAdditionalHistObject.SetBinError(iBin, 0.)
            hAdditionalDrawn.append(hAdditionalHistObject)
            CMS.cmsDraw(hAdditionalHistObject, "lp", mcolor=color_list[idx], lstyle=ROOT.kDashed, fstyle = 0)
            lEntries.append((hAdditionalHistObject, hAdditionalHistName))

    if xLog:
        SetMoreLogXLabels(fCanvs.cd(1))

    fCanvs.Update()
    l, r = fCanvs.GetLeftMargin(), fCanvs.GetRightMargin()
    t = fCanvs.GetTopMargin()
    xRight = 1 - r - 0.03

    # latex: top-right corner, right aligned
    yText = 1 - t - 0.03
    lLatex = []
    for idx, hook in enumerate(hLatex):
        size = 0.040 if idx == 0 else 0.034
        lLatex.append(DrawFittedLatex(fCanvs, hook, xRight, yText, size, 33, 0.45)[0])
        yText -= size + 0.012

    # legend: below the latex; two columns spanning the frame (under the CMS logo) when long
    nColumns = 1 if len(lEntries) <= 5 else 2
    if nColumns == 1:
        fLegend, yLegBottom = MakeLegend(xRight - 0.30, xRight, yText - 0.01, len(lEntries), 0.032, 0.042, 1)
    else:
        fLegend, yLegBottom = MakeLegend(l + 0.03, xRight, min(yText - 0.01, 1 - t - 0.17), len(lEntries), 0.030, 0.040, 2)

    for hObject, hName in lEntries:
        fLegend.AddEntry(hObject, hName, "lp")

    if var.get("AutoYRange", False):
        ceilings = [
            (l, l + 0.30, 1 - t - 0.17),              # CMS logo + extra text
            (xRight - 0.45, xRight, yText),           # latex block
            (fLegend.GetX1(), fLegend.GetX2(), yLegBottom - 0.02),
        ]
        AdjustFrameRange(fCanvs, hRangeHist, ceilings, [], yLog)

    # labels like 0.004 collide with the y title; switch to the x10^-n notation for small values
    if not yLog and CMS.GetcmsCanvasHist(fCanvs).GetMaximum() < 0.05:
        CMS.GetcmsCanvasHist(fCanvs).GetYaxis().SetMaxDigits(2)

    fCanvs.cd().RedrawAxis()

    CMS.SaveCanvas(fCanvs, fOutputPath)
    return fCanvs


def GetDiCanvas(var):

    CMS.SetExtraText("Private Work")
    CMS.SetEnergy("13")
    CMS.SetLumi(var["lumi"])

    hLatex = var["latex"]
    hHist = var["hist"]

    if len(hHist) < 2:
        raise ValueError("var['hist'] must contain a reference and at least one target histogram")

    hRefName = "Nominal"
    if "Nominal" not in hHist.keys():
        hRefName = "Total"
    
    hRefObject = hHist[hRefName]

    hTargets = MakingRatio(hHist, hRefObject)

    fOutputPath = var.get("outputPath", "./temp.pdf")

    xLog = var.get("xLog", False)
    yLog = var.get("yLog", False)
    
    xMin = var.get("xMin", 200)
    xMax = var.get("xMax", 4000)
    
    yMin = 1e-3 if yLog and var.get("yMin", 0) == 0 else var.get("yMin", 0)
    yMax = var.get("yMax", hRefObject.GetBinContent(2) * 1.3)

    if var.get("AutoYRange", False):
        yMin, yMax = MakingUpperPadYRange(hHist, xMin, xMax, yLog)

    rMin = var.get("rMin", 0.5)
    rMax = var.get("rMax", 1.5)

    if var.get("AutoRatioYRange", False):
        rMin, rMax = MakingRatioPadYRange(hTargets, xMin, xMax)
    
    xTitle = var.get("xTitle", "M(#mu#mu) [GeV]")
    yTitle = var.get("yTitle", "Events")
    rTitle = var.get("rTitle", "Ratio")

    fCanvs = CMS.cmsDiCanvas(
        f"fCanv_{hRefObject.GetName()}_{uuid.uuid4()}",
        xMin - 10,
        xMax + 400,
        yMin,
        yMax,
        rMin,
        rMax,
        xTitle,
        yTitle,
        rTitle,
        square = CMS.kSquare,
        extraSpace = 0.1,
        iPos = 11,
    )

    if xLog: 
        fCanvs.cd(1).SetLogx(True)
        fCanvs.cd(2).SetLogx(True)
    
    if yLog: 
        fCanvs.cd(1).SetLogy(True)

    fPadUpper = fCanvs.cd(1)

    lEntries = []

    if len(hTargets) >= 11:
        for idx, (hTargetName, hTargetObject) in enumerate(hTargets.items()):
            CMS.cmsDraw(hTargetObject["object"], "PE", mcolor=ROOT.kGray, lstyle=ROOT.kDashed)

    elif len(hTargets) < 7:
        for idx, (hTargetName, hTargetObject) in enumerate(hTargets.items()):
            CMS.cmsDraw(hTargetObject["object"], "PE", mcolor=ROOT.TColor.GetColor(CMS.petroff_6[idx]))
            lEntries.append((hTargetObject["object"], hTargetName))
    
    elif len(hHist) >= 7 and len(hHist) < 11:
        for idx, (hTargetName, hTargetObject) in enumerate(hTargets.items()):
            CMS.cmsDraw(hTargetObject["object"], "PE", mcolor=ROOT.TColor.GetColor(CMS.petroff_10[idx]))
            lEntries.append((hTargetObject["object"], hTargetName))

    CMS.cmsDraw(hHist[hRefName], "PE", mcolor=ROOT.kBlack)
    lEntries.append((hHist[hRefName], hRefName))
    
    if xLog:
        SetMoreLogXLabels(fPadUpper)

    fPadUpper.Update()
    l, r = fPadUpper.GetLeftMargin(), fPadUpper.GetRightMargin()
    t, b = fPadUpper.GetTopMargin(), fPadUpper.GetBottomMargin()
    xRight = 1 - r - 0.03

    # legend: top-right corner
    nColumns = 1 if len(lEntries) <= 4 else 2
    fLegend, yLegBottom = MakeLegend(xRight - (0.24 if nColumns == 1 else 0.40), xRight, 1 - t - 0.03, len(lEntries), 0.045, 0.058, nColumns)
    for hObject, hName in lEntries:
        fLegend.AddEntry(hObject, hName, "lp")

    # latex: bottom-left corner, first line on top
    xLeft = l + 0.04
    lLatexSize = [0.055] + [0.045] * (len(hLatex) - 1)
    yText = b + 0.04 + sum(size + 0.015 for size in lLatexSize[1:])
    yTextTop = yText + lLatexSize[0] if hLatex else b
    lLatex = []
    textWidth = 0
    for idx, hook in enumerate(hLatex):
        latex, width = DrawFittedLatex(fPadUpper, hook, xLeft, yText, lLatexSize[idx], 11, xRight - xLeft)
        lLatex.append(latex)
        textWidth = max(textWidth, width)
        if idx + 1 < len(hLatex):
            yText -= lLatexSize[idx + 1] + 0.015

    if var.get("AutoYRange", False):
        ceilings = [
            (l, l + 0.30, 1 - t - 0.20),              # CMS logo + extra text
            (fLegend.GetX1(), fLegend.GetX2(), yLegBottom - 0.02),
        ]
        floors = [(xLeft, xLeft + textWidth, yTextTop + 0.02)]
        AdjustFrameRange(fPadUpper, hHist, ceilings, floors, yLog)

    fPadUpper.RedrawAxis()
        
    fCanvs.cd(2)
    CMS.GetcmsCanvasHist(fCanvs.cd(2)).GetYaxis().SetNdivisions(505)


    if len(hTargets) >= 11:
        for idx, (hTargetName, hTargetObject) in enumerate(hTargets.items()):
            CMS.cmsDraw(hTargetObject["ratioToRef"], "PE", mcolor=ROOT.kGray)

    elif len(hTargets) < 7:
        for idx, (hTargetName, hTargetObject) in enumerate(hTargets.items()):
            CMS.cmsDraw(hTargetObject["ratioToRef"], "PE", mcolor=ROOT.TColor.GetColor(CMS.petroff_6[idx]))
    
    elif len(hHist) >= 7 and len(hTargets) < 11:
        for idx, (hTargetName, hTargetObject) in enumerate(hTargets.items()):
            CMS.cmsDraw(hTargetObject["ratioToRef"], "PE", mcolor=ROOT.TColor.GetColor(CMS.petroff_10[idx]))

    ref_line = ROOT.TLine(xMin, 1, xMax, 1)
    CMS.cmsDrawLine(ref_line, lcolor=ROOT.kRed, lstyle=ROOT.kDotted)
    
    if xLog:
        SetMoreLogXLabels(fCanvs.cd(2))
    
    fCanvs.cd(2).RedrawAxis()


    CMS.SaveCanvas(fCanvs, fOutputPath)
    return fCanvs


