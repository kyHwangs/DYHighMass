#!/usr/bin/env python3

import os, ROOT, sys, pickle, argparse
import uuid
import cmsstyle as CMS
import array
import uuid as uuid

import SingleHistEngine as SHE

import PlotContainer
import PlotContainer_CP
import PlotMerger
import Unfolding
import SplitJet
import GetSystematic
import PlotRecoGen
import PlotUnfolded

# import plotterEngine_MUMU as PE
# import EraMerger as EM
# import Plotter as PL

parser = argparse.ArgumentParser()
parser.add_argument(
    '--input',
    default = "output.root",
    help=' : input root file'
)

parser.add_argument(
    '--era',
    default = "2018",
    help=' : era'
)

args = parser.parse_args()

def main(args):

    # pc = PlotContainer_CP.PlotContainer(file_name = args.input)
    # pc.Store()

    # pc = PlotContainer.PlotContainer(file_name = args.input, era = args.era)
    # pc.Store()

    # pm = PlotMerger.PlotMerger(file_name =  args.input)
    # pm.Store()

    # uf = Unfolding.Unfolding(file_name = args.input)
    # uf.Store()

    # sj = SplitJet.SplitJet(file_name = args.input)
    # sj.Store()

    # syst = GetSystematic.GetSystematic(file_name = args.input)
    # syst.Store()

    # prg = PlotRecoGen.PlotRecoGen(file_name = args.input)
    # prg.Store()

    pu = PlotUnfolded.PlotUnfolded(file_name = args.input)
    pu.Store()



if __name__ == "__main__" :

    ROOT.TH1.AddDirectory(False)
    ROOT.TH1.SetDefaultSumw2()
    ROOT.TDirectory.AddDirectory(0);

    main(args)
