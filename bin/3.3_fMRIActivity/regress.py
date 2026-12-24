"""
Created on 10/08/2017

@author: Niklas Pallast
Neuroimaging & Neuroengineering
Department of Neurology
University Hospital Cologne

latest Update: Julian Cramer
"""

import json
from pathlib import Path
import sys,os
import nibabel as nii
import numpy as np
import nipype.interfaces.fsl as fsl
import glob
import shutil
#makes sure to import bet.py
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir)))
from common.fmri_physio import DISCARD, REMOVE
import matched_regression as matched
from common.bet import applyBET, skip_bet_function


def scaleBy10(input_path,inv):
    img = nii.load(input_path)
    imgTemp = img.get_fdata(dtype=np.float32)
    aff = img.affine.copy()

    factor = 0.1 if inv else 10.0
    aff[:3, :3] *= factor

    hdr = img.header.copy()
    hdr.set_data_dtype(np.float32)
    out_img = nii.Nifti1Image(imgTemp, aff, header=hdr)
    out_img.header.set_xyzt_units('mm')
    out_img.set_qform(aff, code=1)
    out_img.set_sform(aff, code=1)

    if not inv:
        fslPath = os.path.join(
            os.path.dirname(input_path),
            os.path.basename(input_path).split('.')[0] + "_fslScaleTemp.nii.gz"
        )
        nii.save(out_img, fslPath)
        return fslPath
    else:
        nii.save(out_img, input_path)
        return input_path


def findRegData(path):
    regMR_list = []
    fileALL = glob.iglob(path+'/*.txt',recursive=True)
    for filename in fileALL:
        regMR_list.append(filename)
    regMR_list.sort()
    return regMR_list

def findSlicesData(path,pre):
    regMR_list = []
    fileALL = glob.iglob(path+'/'+pre+'*.nii.gz',recursive=True)
    for filename in fileALL:
        regMR_list.append(filename)
    regMR_list.sort()
    return regMR_list

def delete5Slides(input_file,regr_Path):
    # scale Nifti data by factor 10
    fslPath = scaleBy10(input_file, inv=False)
    # delete 5 slides
    output_file = os.path.join(os.path.dirname(input_file), os.path.basename(input_file).split('.')[0]) + '_f.nii.gz'
    myROI = fsl.ExtractROI(in_file=fslPath, roi_file=output_file, t_min=DISCARD, t_size=-1)
    print(myROI.cmdline)
    myROI.run()
    os.remove(fslPath)
    # unscale result data by factor 10ˆ(-1)
    output_file = scaleBy10(output_file, inv=True)
    return output_file

def removal_columns(directory, files, shape):
    """Use the generation-time model. Historical unmarked designs had 13 columns."""
    marker = Path(directory) / "physio_model.json"
    model = json.loads(marker.read_text())["model"] if marker.exists() else "legacy"
    if model not in REMOVE:
        raise ValueError(f"Unknown recorded physiology model {model}")
    width = 8 if model == "respiration" else 13
    slices, frames = shape
    if len(files) != slices:
        raise ValueError("Physiology slice count differs from BOLD")
    for path in files:
        design = np.loadtxt(path, ndmin=2)
        if design.shape != (frames, width) or not np.isfinite(design).all():
            raise ValueError(f"Invalid {model} design {path}. Expected {frames} x {width}")
    columns = list(REMOVE[model])
    print(f"Physiology model {model}, removing FSL columns {columns}")
    return columns


def fsl_RegrSliceWise(input_file,txtregr_Path,regr_Path,use_physio=True, temporal=None):
    # scale Nifti data by factor 10
    dataName = os.path.basename(input_file).split('.')[0]
    
    aidamri_dir = os.getcwd()
    temp_dir = os.path.join(os.path.dirname(input_file), "temp")
    
    regrTextFiles = findRegData(txtregr_Path) if use_physio else []
    if use_physio and temporal is not None and not regrTextFiles:
        raise ValueError("Missing recorded physiology designs")
    if len(regrTextFiles) == 0:
        print('No regression with physio data!')
        output_file = os.path.join(regr_Path,
                                   os.path.basename(input_file).split('.')[0]) + '_RGR.nii.gz'
        shutil.copyfile(input_file, output_file)
        return output_file


    columns = removal_columns(txtregr_Path, regrTextFiles, nii.load(input_file).shape[2:])
    if temporal is not None:
        matched_dir = Path(regr_Path) / "matched_design"
        matched_dir.mkdir()
        drift = np.loadtxt(regrTextFiles[0], ndmin=2).shape[1] - 2
        columns = [i - int(i > drift) for i in columns if i != drift]
        (matched_dir / "columns.json").write_text(json.dumps(
            dict(omitted_original_column=drift, remove_columns=columns), indent=2
        ) + "\n")
    os.chdir(temp_dir)
    fslPath = scaleBy10(input_file, inv=False)
    # split input_file in slices
    mySplit = fsl.Split(in_file=fslPath, dimension='z', out_base_name=dataName)
    print(mySplit.cmdline)
    mySplit.run()
    os.remove(fslPath)

    # sparate ref and src volume in slices
    sliceFiles = findSlicesData(os.getcwd(), dataName)




    if not len(regrTextFiles) == len(sliceFiles):
        sys.exit('Error: Not enough .txt-Files in %s' % txtregr_Path)

    print('Start separate slice Regression ... ')

    # start to regression slice by slice
    print('For all slices ...')
    for i in range(len(sliceFiles)):
        slc = sliceFiles[i]
        regr = regrTextFiles[i]
        output_file = os.path.join(regr_Path, os.path.basename(slc))
        source = slc
        if temporal is not None:
            source, regr = matched.prepare_recorded_slice(slc, regr, matched_dir, temporal)
        myRegr = fsl.FilterRegressor(in_file=source,design_file=regr,out_file=output_file,filter_columns=columns)
        print(myRegr.cmdline)
        myRegr.run()
        if source != slc:
            os.remove(source)
        os.remove(slc)


    # merge slices to a single volume
    mcf_sliceFiles = findSlicesData(regr_Path, dataName)
    output_file = os.path.join(regr_Path,
                               os.path.basename(input_file).split('.')[0]) + '_RGR.nii.gz'
    myMerge = fsl.Merge(in_files=mcf_sliceFiles, dimension='z', merged_file=output_file)
    print(myMerge.cmdline)
    myMerge.run()

    for slc in mcf_sliceFiles: os.remove(slc)

    # unscale result data by factor 10ˆ(-1)
    output_file = scaleBy10(output_file, inv=True)
    
    os.chdir(aidamri_dir)

    return output_file

def getMask(input_file,threshold):
    threshold = threshold/10
    output_file = os.path.join(os.path.dirname(input_file), 'mask.nii.gz')
    thres = fsl.Threshold(in_file=input_file,thresh=threshold,out_file=output_file,output_datatype='char',args='-Tmin -bin')
    print(thres.cmdline)
    thres.run()
    return output_file

def dilF(input_file):
    output_file = os.path.join(os.path.dirname(input_file), 'mask.nii.gz')
    mydilf = fsl.DilateImage(in_file=input_file, operation='max', out_file=output_file)
    print(mydilf.cmdline)
    mydilf.run()
    return output_file

def applyMask(input_file,mask_file,appendix):
    output_file = os.path.join(os.path.dirname(input_file), os.path.basename(input_file).split('.')[0]) + appendix+ '.nii.gz'
    myMaskapply = fsl.ApplyMask(in_file=input_file, out_file=output_file, mask_file=mask_file)
    print(myMaskapply.cmdline)
    myMaskapply.run()
    return output_file

def getMean(input_file,appendix):
    output_file = os.path.join(os.path.dirname(input_file), appendix+'.nii.gz')
    myMean = fsl.MeanImage(in_file=input_file, out_file=output_file)
    print(myMean.cmdline)
    myMean.run()
    return output_file

def applySusan(input_file,meanintensity,FWHM,mean_func):
    # scale Nifti data by factor 10
    fslPath = scaleBy10(input_file, inv=False)
    meanPath = scaleBy10(mean_func, inv=False)
    output_file = os.path.join(os.path.dirname(input_file),
                               os.path.basename(input_file).split('RGR')[0]) + 'SRGR.nii.gz'

    mySusan = fsl.SUSAN(in_file=fslPath, brightness_threshold=meanintensity, fwhm=FWHM, dimension=2,
                        use_median=1, usans=[(meanPath, meanintensity), ], out_file=output_file)
    print(mySusan.cmdline)
    mySusan.run()
    os.remove(fslPath)
    os.remove(meanPath)
    output_file = scaleBy10(output_file, inv=True)
    return  output_file

def mathOperation(input_file,scale_factor):
    output_file = os.path.join(os.path.dirname(input_file),  os.path.basename(input_file).split('.')[0])+'_intnorm.nii.gz'
    myMath = fsl.BinaryMaths(in_file=input_file,operand_value =scale_factor,operation='mul',out_file=output_file)
    print(myMath.cmdline)
    myMath.run()
    return output_file


def fsl_slicetimeCorrector(input_file, costum_timings, slice_order, TR):
    output_file = os.path.join(os.path.dirname(input_file),
                               os.path.basename(input_file).split('.')[0]) + '_st.nii.gz'
    st = fsl.SliceTimer(in_file=input_file, custom_timings=costum_timings, custom_order=slice_order, time_repetition=TR, out_file=output_file)
    st.run()
    return output_file


def filterFSL(input_file,highpass,tempMean, *, baseline=None):
    outputSFRGR = os.path.join(os.path.dirname(input_file), os.path.basename(input_file).split('SRGR')[0])+'SFRGR.nii.gz'
    if baseline is not None:
        outputSFRGR = baseline
    myHP = fsl.TemporalFilter(in_file = input_file,highpass_sigma=highpass, args='-add '+tempMean,out_file=outputSFRGR)
    print(myHP.cmdline)
    myHP.run()
    return threshold_output(outputSFRGR) if baseline is None else outputSFRGR


def threshold_output(outputSFRGR):
    input_file = outputSFRGR
    output_file = os.path.join(os.path.dirname(input_file),  os.path.basename(input_file).split('.')[0])+'_thres_mask.nii.gz'
    #input_file = getMean(input_file,'HPmean')
    thres = fsl.Threshold(in_file=input_file, thresh=17, out_file=output_file, output_datatype='float',use_robust_range=True,args='-Tmean -bin')
    print(thres.cmdline)
    thres.run()

    return outputSFRGR


#adjust default parameters if needed
def startRegression(input_File, FWHM=3.0, cutOff_sec=100.0, TR=1.0, stc=False,
                    slice_order=None, costum_timings=None,
                    bet_method="bet", frac=0.35, radius=45,
                    gradient=0.1, center=None, use_physio=True,
                    nuisance=False, temporal_mode="historical"):
    # generate folder regr images
    
    origin_Path = os.path.dirname(os.path.dirname(input_File))
    regr_Path = os.path.join(origin_Path, 'regr')

    if nuisance and (use_physio or temporal_mode == "historical"):
        raise ValueError("Nuisance requires matched filtering without recorded regression")
    stem = Path(input_File).name.removesuffix("_mcf.nii.gz")
    temporal = None
    if temporal_mode != "historical":
        temporal = matched.TemporalFilter(
            temporal_mode, TR, nii.load(input_File).shape[3] - DISCARD, cutOff_sec
        )

    if os.path.exists(regr_Path):
        shutil.rmtree(regr_Path)
    os.mkdir(regr_Path)

    print("Regression started (wait!)")
    # perform slice time correction
    if stc:
        input_File = fsl_slicetimeCorrector(input_File, costum_timings, slice_order, TR)

    # delete the first slides
    input_File5Sub = delete5Slides(input_File, regr_Path)


    # proof regression files
    txtregr_Path = os.path.join(origin_Path, 'txtRegrPython')

    # slive wise regression with physio data
    regr_FileReal = fsl_RegrSliceWise(input_File5Sub, txtregr_Path, regr_Path, use_physio, temporal)

    # get mean
    meanRegr_File = getMean(regr_FileReal,'mean2')
    if bet_method == "skip":
        file_nameEPI_BET, mask_file = skip_bet_function(meanRegr_File, return_mask=True)
    else:
        file_nameEPI_BET, mask_file = applyBET(
            meanRegr_File,
            frac=frac,
            radius=radius,
            horizontal_gradient=gradient,
            use_bet4animal=bet_method == "bet4animal",
            center=center,
            return_mask=True
        )
    os.remove(meanRegr_File)
    regr_File = applyMask(regr_FileReal,mask_file,'')


    #  "robust intensity range" which calculates values similar to the 98% percentiles
    myStat = fsl.ImageStats(in_file=regr_File,op_string='-p 98',terminal_output='allatonce')
    print(myStat.cmdline)
    stat_result = myStat.run()
    upperp = stat_result.outputs.out_stat

    # get binary mask
    mask = getMask(regr_File, upperp)

    # "robust intensity range" which calculates values similar to the 50% percentiles with mask
    myStat = fsl.ImageStats(in_file=regr_File, op_string=' -k ' +mask+ ' -p 50 ',mask_file=mask ,terminal_output='allatonce')
    print(myStat.cmdline)
    stat_result = myStat.run()
    meanintensity = stat_result.outputs.out_stat
    meanintensity = meanintensity*0.75

    # maxmium filter of mask
    mask = dilF(mask)

    # apply mask on regrFile
    thresRegr_file = applyMask(regr_File,mask,'thres')

    # get mean of masked regr-Dataset
    mean_func = getMean(thresRegr_file,'mean_func')

    # FWHM = 3.0
    # sigma = FWHM/(2 * np.sqrt(2 * np.log(2))) = 1.27
    srgr_file = applySusan(thresRegr_file,meanintensity,FWHM,mean_func)

    # apply mask on srgr_file
    smmothSRegr_file = applyMask(srgr_file,mask,'_smooth')
    inscalefactor = 10000.0/meanintensity

    # multiply image with inscalefactor
    intnormSrgr_file = mathOperation(smmothSRegr_file,inscalefactor)

    if temporal is None:
        tempMean = getMean(intnormSrgr_file, 'tempMean')
        filtered_image = filterFSL(intnormSrgr_file, cutOff_sec / (2 * TR), tempMean)
        info = dict(temporal_filter="historical", highpass_seconds=cutOff_sec,
                    tr_seconds=TR, matrix_trim_each=0)
    else:
        filtered_image = srgr_file.removesuffix("SRGR.nii.gz") + "SFRGR.nii.gz"
        if use_physio:
            # The FSL slice fit already received matched filtered data and design.
            img = nii.load(intnormSrgr_file)
            matched.save_image(img, img.get_fdata(dtype=np.float32), filtered_image, TR)
        else:
            baseline = filterFSL(
                intnormSrgr_file, temporal.sigma, getMean(intnormSrgr_file, "tempMean"),
                baseline=filtered_image.removesuffix("_SFRGR.nii.gz") + "_highpass.nii.gz",
            )
            matched.finish_bold(
                baseline, filtered_image, temporal, func=origin_Path,
                tissue=thresRegr_file if nuisance else None, stem=stem,
            )
        threshold_output(filtered_image)
        info = temporal.metadata()
    info["regression"] = "physio" if use_physio else ("nuisance" if nuisance else "none")
    marker = Path(txtregr_Path) / "physio_model.json"
    if use_physio:
        info["physio_model"] = json.loads(marker.read_text())["model"] if marker.exists() else "legacy"
    (Path(regr_Path) / "processing.json").write_text(json.dumps(info, indent=2) + "\n")

    print('Regression completed!')
    return regr_FileReal, srgr_file ,filtered_image

if __name__ == "__main__":


    import argparse
    parser = argparse.ArgumentParser(description='Regression of fMRI data')

    requiredNamed = parser.add_argument_group('required named arguments')
    requiredNamed.add_argument('-i','--input', help='Path to input file',required=True)
    parser.add_argument('--bet', choices=["skip", "bet", "bet4animal"], type=str.lower, default="bet",
                        help='Brain extraction method: skip, bet or bet4animal. Default: bet')
    parser.add_argument('--bet-frac', type=float, default=0.35, help='BET fractional intensity threshold')
    parser.add_argument('--bet-radius', type=int, default=45, help='BET head radius in mm')
    parser.add_argument('--bet-gradient', type=float, default=0.1, help='BET horizontal gradient')
    parser.add_argument('-c', '--center', nargs=3, type=float, default=None, help='BET center as x y z')
    args = parser.parse_args()


    if args.input is not None and args.input is not None:
        input = args.input
    if not os.path.exists(input):
        sys.exit("Error: '%s' does not exist." % (input,))

    result = startRegression(
        input,
        bet_method=args.bet,
        frac=args.bet_frac,
        radius=args.bet_radius,
        gradient=args.bet_gradient,
        center=args.center
    )
