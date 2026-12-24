"""
Created on 10/08/2017

@author: Niklas Pallast
Neuroimaging & Neuroengineering
Department of Neurology
University Hospital Cologne

latest Update: Julian Cramer
"""


import sys, os
import nipype.interfaces.fsl as fsl
import nibabel as nii
import numpy as np
import glob
import shutil
import regress
import getSingleRegTable
import cv2
import create_seed_rois
import fsl_mean_ts
from pathlib import Path 
#makes sure to import bet.py
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir)))
from common.bet import applyBET, skip_bet_function
from common.fmri_physio import (
    DEFAULT_MODEL, MODEL_HELP, MODELS, REGRESSION_MODES, REGRESSION_HELP,
    TEMPORAL_MODES, TEMPORAL_HELP, matrix_edge_frames,
)
from common.artifact_manifest import start_output_tracking
from common.script_logging import setup_script_logging
from common.fmri_metadata import DEFAULT_TR_SECONDS, positive_tr, read_fmri_metadata, resolve_tr

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir, os.pardir))


def copyAtlasOfData(path,post,labels):
    fileALL = glob.glob(path + '/*' + post + '.nii.gz')
    if fileALL.__len__()>1:
        sys.exit("Error: '%s' has no related Atlas File." % (path,))
    else:
        fileALL = fileALL[0]

    print("Copy Atlas Data and generate seed ROIs")
    #pathfMRI = os.path.join(os.path.dirname(path),'fMRI')
    outputRois = create_seed_rois.startSeedPoint(in_atlas=os.path.join(path, os.path.basename(fileALL)),in_labels=labels)
    return outputRois

def imgScaleResize(img):
    newImg = np.zeros([128,128,20,355])
    for i in range(img.shape[3]):
        for j in range(img.shape[2]):
            newImg[:, :, j, i] = cv2.resize(
                img[:, :, j, i],
                (newImg.shape[1], newImg.shape[0]),
                interpolation=cv2.INTER_NEAREST
            )

    return newImg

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

    if inv is False:
        fslPath = os.path.join(
            os.path.dirname(input_path),
            os.path.basename(input_path).split('.')[0] + "_fslScaleTemp.nii.gz"
        )
        nii.save(out_img, fslPath)
        return fslPath
    elif inv is True:
        nii.save(out_img, input_path)
        return input_path
    else:
        sys.exit("Error: inv - parameter should be a boolean.")

def findSlicesData(path,pre):
    regMR_list = []
    fileALL = glob.iglob(path+'/'+pre+'*.nii.gz',recursive=True)
    for filename in fileALL:
        regMR_list.append(filename)
    regMR_list.sort()
    return regMR_list

def copyEPIToProcessingFolder(file_name, proc_Path):
    output_file = os.path.join(proc_Path, os.path.basename(file_name))
    shutil.copyfile(file_name, output_file)
    return output_file


def getEPIMean(file_name,proc_Path):
    output_file = os.path.join(proc_Path, os.path.basename(file_name).split('.')[0]) + 'mean.nii.gz'
    myMean = fsl.MeanImage(in_file=file_name, out_file=output_file)
    print(myMean.cmdline)
    myMean.run()
    return output_file

def applyMask(input_file,mask_file):
    output_file = os.path.join(os.path.dirname(input_file), os.path.basename(input_file).split('.')[0]) + 'BET.nii.gz'
    myMaskapply = fsl.ApplyMask(in_file=input_file, out_file=output_file, mask_file=mask_file)
    print(myMaskapply.cmdline)
    myMaskapply.run()
    return output_file

def fsl_SeparateSliceMoCo(input_file,par_folder):
    # scale Nifti data by factor 10
    dataName = os.path.basename(input_file).split('.')[0]

    aidamri_dir = os.getcwd()
    temp_dir = os.path.join(os.path.dirname(input_file), "temp")
    if not os.path.exists(temp_dir):
        os.mkdir(temp_dir)

    fslPath = scaleBy10(input_file, inv=False)
    os.chdir(temp_dir)
    mySplit= fsl.Split(in_file=fslPath,dimension='z',out_base_name = dataName)
    print(mySplit.cmdline)
    mySplit.run()
    os.remove(fslPath)


    # sparate ref and src volume in slices
    sliceFiles = findSlicesData(os.getcwd(),dataName)

    #start to correct motions slice by slice
    for i in  range(len(sliceFiles)):
        slc = sliceFiles[i]
        # ref = refFiles[i]
        # take epi as ref
        output_file = os.path.join(par_folder,os.path.basename(slc))
        myMCFLIRT = fsl.preprocess.MCFLIRT(in_file=slc,out_file=output_file,save_plots=True,terminal_output='none')
        myMCFLIRT.run()
        os.remove(slc)
        # os.remove(ref)

    # merge slices to a single volume

    mcf_sliceFiles = findSlicesData(par_folder,dataName)
    output_file = os.path.join(os.path.dirname(input_file),
                               os.path.basename(input_file).split('.')[0]) + '_mcf.nii.gz'
    myMerge = fsl.Merge(in_files=mcf_sliceFiles,dimension='z',merged_file =output_file)
    print(myMerge.cmdline)
    myMerge.run()

    for slc in mcf_sliceFiles: os.remove(slc)

    # unscale result data by factor 10ˆ(-1)
    output_file = scaleBy10(output_file, inv=True)
    
    #os.remove(temp_dir)
    os.chdir(aidamri_dir)

    return output_file

def copyRawPhysioData(file_name,i32_Path,metadata=None):
    content = read_fmri_metadata(file_name) if metadata is None else metadata
    if "ScanID" not in content:
        print("Warning: No ScanID in metadata for '%s'; skipping physio lookup." % (file_name,))
        return []

    image = Path(file_name).absolute()
    physioPath = image.parent.parent.parent.parent / "Physio"
    if not physioPath.is_dir():
        print(f"No Physio directory at '{physioPath}'.")
        return []

    sub_name = image.name.split("_")[0].removeprefix("sub-")
    studyName = image.parents[1].name.removeprefix("ses-")
    relatedPhysioData = []
    scanid = str(content["ScanID"]) + ".I32"
    conditions = [sub_name , studyName]
    for file in glob.iglob(os.path.join(physioPath, "**", "*" + scanid), recursive=True):
        filename = os.path.basename(file)
        if not filename.startswith("._") and all(condition in filename for condition in conditions):
            relatedPhysioData.append(file)

    if len(relatedPhysioData)>1:
        sys.exit("Warning: '%s' has no unique physio data for scan %s." % (physioPath, scanid,))
    if len(relatedPhysioData) == 0:
        print("Warning: '%s' has no related physio data for scan %s." % (physioPath, scanid,))
        return []

    physioFile_name = relatedPhysioData[0]
    print('Copy related physio data %s to rawMoData' % (physioFile_name,))
    shutil.copyfile(physioFile_name, os.path.join(i32_Path,os.path.basename(physioFile_name)))

    return physioFile_name

def create_txt_file(file, data):
    import time
    with open(file, "w") as outfile:
        for data_point in data:
            outfile.write(''.join([str(data_point), '\n']))

    time.sleep(1.0)

def delete_txt_file(file):
    os.remove(file)

def startProcess(
    Rawfile_name,
    bet_method="bet",
    frac=0.35,
    radius=45,
    gradient=0.1,
    center=None,
    metadata=None,
    physio_model=DEFAULT_MODEL,
    lookup_physio=True,
):
    # generate folder for images
    origin_Path = os.path.dirname(Rawfile_name)
    proc_Path = os.path.join(origin_Path, 'rs-fMRI_niiData')
    if os.path.exists(proc_Path):
        shutil.rmtree(proc_Path)
    os.mkdir(proc_Path)

    # generate folder for motion correction files
    par_Path = os.path.join(origin_Path, 'rs-fMRI_mcf')
    if os.path.exists(par_Path):
        shutil.rmtree(par_Path)
    os.mkdir(par_Path)

    # generate folder for motion correction files
    subFile= os.path.basename(Rawfile_name).split('.')[0]
    subFile = '%s_mcf.mat' % subFile
    par_Path = os.path.join(par_Path,subFile)
    if os.path.exists(par_Path):
        shutil.rmtree(par_Path)
    os.mkdir(par_Path)

    # generate folder for physio data
    i32_Path = os.path.join(origin_Path, 'rawMonData')
    if lookup_physio:
        if os.path.exists(i32_Path):
            shutil.rmtree(i32_Path)
        os.mkdir(i32_Path)

    # copy raw EPI without changing voxel array orientation
    file_name = copyEPIToProcessingFolder(Rawfile_name,proc_Path)

    # calculate EPIMean
    file_nameEPI = getEPIMean(file_name,proc_Path)

    # apply BET on EPImean
    if bet_method == "skip":
        file_nameEPI_BET, mask_file = skip_bet_function(file_nameEPI, return_mask=True)
    else:
        file_nameEPI_BET,mask_file = applyBET(
            file_nameEPI,
            frac=frac,
            radius=radius,
            horizontal_gradient=gradient,
            use_bet4animal=bet_method == "bet4animal",
            center=center,
            return_mask=True
        )

    #apply Mask on original dataset
    applyMask(file_name,mask_file)

    # apply motion correction on original dataset with EPImean as reference
    mcfFile_name=fsl_SeparateSliceMoCo(file_name,par_Path)

    # apply mean on motion corrected data
    getEPIMean(mcfFile_name, proc_Path)

    if not lookup_physio:
        return mcfFile_name

    # copy physio data to rawMonData-Folder
    relatedPhysioFolder = copyRawPhysioData(Rawfile_name,i32_Path,metadata=metadata)

    # get Regression Values
    if len(relatedPhysioFolder) != 0:
        getSingleRegTable.getRegrTable(
            origin_Path, relatedPhysioFolder, par_Path, physio_model=physio_model,
            metadata=metadata if metadata is not None else read_fmri_metadata(Rawfile_name),
            expected_shape=nii.load(mcfFile_name).shape[2:],
        )
    else:
        print("No matched I32 recording. Continuing without physiology regression.")

    return mcfFile_name

def main(argv=None):

    cutOff_sec = 100.0
    FWHM = 3.0

    import argparse
    parser = argparse.ArgumentParser(description='Process fMRI data')
    requiredNamed = parser.add_argument_group('required arguments')
    requiredNamed.add_argument('-i', '--input', help='Path to the RAW data of rsfMRI NIfTI file', required=True)

    parser.add_argument('-t', '--TR', '--tr', dest='tr', type=positive_tr, default=None,
                        help=f'TR in seconds; priority: --tr > JSON RepetitionTime > '
                             f'fallback {DEFAULT_TR_SECONDS} s')
    parser.add_argument('-c', '--cutOff-sec', type=positive_tr, default=cutOff_sec, help='High-pass filter cutoff sec')
    parser.add_argument('-f', '--FWHM', default=FWHM, help='Full width at half maximum')
    parser.add_argument('-stc', '--slicetimecorrection', action='store_true', help='perform slice time correction')
    parser.add_argument('--bet', choices=["skip", "bet", "bet4animal"], type=str.lower, default="bet",
                        help='Brain extraction method for fMRI process: skip, bet or bet4animal. Default: bet')
    parser.add_argument('--bet-frac', type=float, default=0.35, help='BET fractional intensity threshold')
    parser.add_argument('--bet-radius', type=int, default=45, help='BET head radius in mm')
    parser.add_argument('--bet-gradient', type=float, default=0.1, help='BET horizontal gradient')
    parser.add_argument('-ctr', '--center', nargs=3, type=float, default=None, help='BET center as x y z')

    parser.add_argument("--regression", choices=REGRESSION_MODES, default="auto", help=REGRESSION_HELP)
    parser.add_argument("--temporal-filter", choices=TEMPORAL_MODES, default="highpass", help=TEMPORAL_HELP)
    parser.add_argument("--physio-model", choices=MODELS, default=DEFAULT_MODEL, help=MODEL_HELP)
    args = parser.parse_args(argv)

    stc = args.slicetimecorrection

    labels = os.path.join(REPO_ROOT, 'lib', 'annotation_50CHANGEDanno_label_IDs.txt')
    labelNames = os.path.join(REPO_ROOT, 'lib', 'annoVolume.nii.txt')
    labels2000 = os.path.join(REPO_ROOT, 'lib', 'annotation_50CHANGEDanno_label_IDs+2000.txt')
    labelNames2000 = os.path.join(REPO_ROOT, 'lib', 'annoVolume+2000_rsfMRI.nii.txt')
    input_file = os.path.abspath(args.input)
    if not os.path.exists(input_file):
        sys.exit(f"Error: input file does not exist: {input_file}")
    start_output_tracking(os.path.dirname(input_file), "func", "processing")
    setup_script_logging(os.path.dirname(input_file), "process.log")

    metadata = read_fmri_metadata(input_file)
    TR = resolve_tr(metadata, args.tr)
    cutOff_sec = args.cutOff_sec
    if "VolumeTiming" in metadata and args.temporal_filter != "historical":
        timing = np.asarray(metadata["VolumeTiming"], dtype=float)
        if timing.ndim != 1 or len(timing) < 2 or not np.allclose(
            np.diff(timing), TR, rtol=1e-4, atol=1e-4
        ):
            parser.error("Matched filtering requires uniform VolumeTiming consistent with TR")
    if args.temporal_filter.startswith("bp"):
        if cutOff_sec != 100:
            parser.error("The bandpass has a fixed 0.01 Hz lower cutoff")
        high = 0.10 if args.temporal_filter == "bp100" else 0.20
        if high >= 0.5 / TR:
            parser.error("Bandpass cutoff must be below Nyquist")
        print("Resting-state bandpass selected. Check task timing before using for task fMRI.")
    if args.temporal_filter == "historical" and args.regression == "nuisance":
        parser.error("Historical filtering cannot be used with Allen nuisance regression")
    if stc:
        missing = [key for key in ('ObjOrderList', 'costum_timings') if key not in metadata]
        if missing:
            parser.error('Slice time correction requires JSON fields: ' + ', '.join(missing))

    mcfFile_name = startProcess(
        input_file,
        bet_method=args.bet,
        frac=args.bet_frac,
        radius=args.bet_radius,
        gradient=args.bet_gradient,
        center=args.center,
        metadata=metadata,
        physio_model=args.physio_model,
        lookup_physio=args.regression in ("auto", "physio"),
    )
    # Only lookup modes recreate rawMonData. Bypass modes ignore stale files.
    recorded = args.regression in ("auto", "physio") and any(
        (Path(input_file).parent / "rawMonData").glob("*.I32")
    )
    if args.regression == "physio" and not recorded:
        sys.exit("Recorded physiology required but no matched I32 file was found")
    use_physio = recorded
    nuisance = args.regression == "nuisance" or (args.regression == "auto" and not recorded)
    if nuisance and args.temporal_filter == "historical":
        sys.exit("Historical filtering needs a recording or explicit --regression none")
    selected = args.physio_model if use_physio else ("Allen nuisance" if nuisance else "none")
    print(f"Regression selected: {selected}. Temporal filter: {args.temporal_filter}")

    timings = {}
    if stc:
        for key, filename, field in (
            ("costum_timings", "tcostum.txt", "costum_timings"),
            ("slice_order", "slice_order.txt", "ObjOrderList"),
        ):
            timings[key] = os.path.join(Path(input_file).parent, filename)
            create_txt_file(timings[key], metadata[field])
    try:
        _, _, sfrgr_file = regress.startRegression(
            mcfFile_name, FWHM, cutOff_sec, TR, stc,
            bet_method=args.bet, frac=args.bet_frac, radius=args.bet_radius,
            gradient=args.bet_gradient, center=args.center, use_physio=use_physio,
            nuisance=nuisance, temporal_mode=args.temporal_filter, **timings,
        )
    finally:
        for path in timings.values():
            delete_txt_file(path)
    print(f"sfrgr_file {sfrgr_file}")

    trim = matrix_edge_frames(args.temporal_filter, TR)
    atlasPath = os.path.dirname(input_file)
    roisPath = copyAtlasOfData(atlasPath,'Anno_parental',labels)

    fslMeantsFile = fsl_mean_ts.start_fsl_mean_ts(sfrgr_file, roisPath, labelNames, 'MasksTCs.', trim_each=trim)

    roisPath = copyAtlasOfData(atlasPath, 'AnnoSplit_parental', labels2000)

    fslMeantsFile = fsl_mean_ts.start_fsl_mean_ts(sfrgr_file, roisPath, labelNames2000, 'MasksTCsSplit.', trim_each=trim)


if __name__ == "__main__":
    main()
