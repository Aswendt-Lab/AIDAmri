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
from common.fmri_physio import DEFAULT_MODEL, MODEL_HELP, MODELS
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

    sub_name = (Path(file_name).name.split("_")[0]).split("-")[1]
    studyName = (Path(os.path.dirname(os.path.dirname(file_name))).name).split("-")[1]
    physioPath = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(file_name)))),'Physio')
    scanid = None

    relatedPhysioData = []
    scanid = str(content["ScanID"]) + ".I32"

    if not os.path.exists(physioPath):
        print("Error: '%s' is not an existing Physio directory." % (physioPath,))
        return []

    conditions = [sub_name , studyName]
    for file in glob.iglob(os.path.join(physioPath, "**", "*" + scanid), recursive=True):
        filename = os.path.basename(file)
        if not filename.startswith("._") and all(condition in filename for condition in conditions):
            relatedPhysioData.append(file)

    if len(relatedPhysioData)>1:
        sys.exit("Warning: '%s' has no unique physio data for scan %s." % (physioPath, scanid,))
    if len(relatedPhysioData) == 0:
        print("Error: '%s' has no related physio data for scan %s." % (physioPath, scanid,))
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
    if  os.path.exists(i32_Path):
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
    parser.add_argument('-c', '--cutOff-sec', default=cutOff_sec, help='High-pass filter cutoff sec')
    parser.add_argument('-f', '--FWHM', default=FWHM, help='Full width at half maximum')
    parser.add_argument('-stc', '--slicetimecorrection', action='store_true', help='perform slice time correction')
    parser.add_argument('--bet', choices=["skip", "bet", "bet4animal"], type=str.lower, default="bet",
                        help='Brain extraction method for fMRI process: skip, bet or bet4animal. Default: bet')
    parser.add_argument('--bet-frac', type=float, default=0.35, help='BET fractional intensity threshold')
    parser.add_argument('--bet-radius', type=int, default=45, help='BET head radius in mm')
    parser.add_argument('--bet-gradient', type=float, default=0.1, help='BET horizontal gradient')
    parser.add_argument('-ctr', '--center', nargs=3, type=float, default=None, help='BET center as x y z')

    parser.add_argument("--physio-model", choices=MODELS, default=DEFAULT_MODEL, help=MODEL_HELP)
    args = parser.parse_args(argv)

    stc = args.slicetimecorrection

    labels = os.path.join(REPO_ROOT, 'lib', 'annotation_50CHANGEDanno_label_IDs.txt')
    labelNames = os.path.join(REPO_ROOT, 'lib', 'annoVolume.nii.txt')
    labels2000 = os.path.join(REPO_ROOT, 'lib', 'annotation_50CHANGEDanno_label_IDs+2000.txt')
    labelNames2000 = os.path.join(REPO_ROOT, 'lib', 'annoVolume+2000_rsfMRI.nii.txt')
    input_file = None
    if args.input is not None and args.input is not None:
        input_file = args.input
    if not os.path.exists(input_file):
        sys.exit(f"Error: input file does not exist: {input_file}")
    start_output_tracking(os.path.dirname(input_file), "func", "processing")
    setup_script_logging(os.path.dirname(input_file), "process.log")

    metadata = read_fmri_metadata(input_file)
    TR = resolve_tr(metadata, args.tr)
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
    )
    # startProcess recreates rawMonData for this scan. Ignore leftover designs
    # when rerunning a previously recorded scan without a matching waveform.
    use_physio = any((Path(input_file).parent / "rawMonData").glob("*.I32"))

    
    # if stc is activated find parameters
    if stc: 
        print("Starting Regression with slice time correction:")
        slice_order = metadata["ObjOrderList"]
        costum_timings = metadata["costum_timings"]

        # create costum timings txt file
        costum_timings_path = os.path.join(Path(input_file).parent, "tcostum.txt")
        create_txt_file(costum_timings_path, costum_timings)
        
        # create slice order txt file
        slice_order_path = os.path.join(Path(input_file).parent, "slice_order.txt")
        create_txt_file(slice_order_path, slice_order)
        
        rgr_file, srgr_file, sfrgr_file = regress.startRegression(
            mcfFile_name,
            FWHM,
            cutOff_sec,
            TR,
            stc,
            slice_order_path,
            costum_timings_path,
            bet_method=args.bet,
            frac=args.bet_frac,
            radius=args.bet_radius,
            gradient=args.bet_gradient,
            center=args.center,
            use_physio=use_physio,
        )

        # delete temp txt files
        delete_txt_file(costum_timings_path)
        delete_txt_file(slice_order_path)

    else:
        print("Starting Regression without slice time correction:")
        rgr_file, srgr_file, sfrgr_file = regress.startRegression(
            mcfFile_name,
            FWHM,
            cutOff_sec,
            TR,
            stc,
            bet_method=args.bet,
            frac=args.bet_frac,
            radius=args.bet_radius,
            gradient=args.bet_gradient,
            center=args.center,
            use_physio=use_physio,
        )
        print(f"sfrgr_file {sfrgr_file}")

    

    atlasPath = os.path.dirname(input_file)
    roisPath = copyAtlasOfData(atlasPath,'Anno_parental',labels)

    fslMeantsFile = fsl_mean_ts.start_fsl_mean_ts(sfrgr_file, roisPath, labelNames, 'MasksTCs.')

    roisPath = copyAtlasOfData(atlasPath, 'AnnoSplit_parental', labels2000)

    fslMeantsFile = fsl_mean_ts.start_fsl_mean_ts(sfrgr_file, roisPath, labelNames2000, 'MasksTCsSplit.')


if __name__ == "__main__":
    main()
