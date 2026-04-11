# -*- coding: utf-8 -*-
"""Surface Data Processing Script for fMRI volume to surface conversion"""

import os
import argparse
import nibabel as nib
from os.path import join, exists
import numpy as np
import sys

def setup_environment():
    """Set FSL and FreeSurfer environment variables"""
    # Add FSL bin path to environment variables for calling FSL commands
    os.environ["FSLDIR"] = "/usr/local/fsl"
    os.environ["PATH"] += os.pathsep + "/usr/local/fsl/bin"
    # Set FreeSurfer installation directory for calling FreeSurfer commands
    os.environ["FREESURFER_HOME"] = "/usr/local/freesurfer"
    os.environ["PATH"] += os.pathsep + os.path.join(os.environ["FREESURFER_HOME"], "bin")
    os.environ["SUBJECTS_DIR"] = "/usr/local/freesurfer/subjects/"

def parse_arguments():
    """Parse command line arguments"""
    parser = argparse.ArgumentParser(
        description='fMRI data volume to surface conversion and standardization processing',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    
    parser.add_argument('--sub', '-s', nargs='+', default='sub-04',
                        help='List of subjects')
    
    parser.add_argument('--sessions', '-ses', nargs='+', default=['ses-40'],
                        help='List of sessions, e.g.: ses-01 ses-02')

    parser.add_argument('--session-range', '-sr', type=str, metavar='START-END',
                        help='Session range, format: start-end, e.g.: 1-10 (will automatically generate ses-01 to ses-10)')
    
    parser.add_argument('--glm-type', '-g', type=int, choices=[0, 1], default=0,
                        help='GLM type index')
    
    parser.add_argument('--fsaverage', '-f', choices=['fsaverage', 'fsaverage5'], default='fsaverage',
                        help='Standard surface template')
        
    parser.add_argument('--datatype', '-d', choices=['nsd', 'our'], default='our',
                        help='Data type')
    
    parser.add_argument('--surf-fwhm', '-w', type=float, default=4.0,
                        help='Surface smoothing parameter')
    
    return parser.parse_args()

name = '_sm_4'

def get_paths(datatype):
    """Set paths based on data type"""
    if datatype == 'nsd':
        preproc_dir = '/opt/data/private/lq/data/NSD/nsddata_preprocdata/'
    else:  # datatype == 'our'
        preproc_dir = '/cy/data/preprocdata/'
    
    results_dir = f"/cy/data/betas{name}/"
    return preproc_dir, results_dir

def run_command(cmd):
    """Execute system command"""
    print(f"Executing command: {cmd}")
    result = os.system(cmd)
    if result != 0:
        print(f"Warning: Command execution returned non-zero status code {result}")
        return False
    return True

def process_session_arguments(args):
    """Process session arguments, supporting both range and list formats"""
    sessions = []
    
    # If session-range parameter is specified
    if args.session_range:
        try:
            start, end = map(int, args.session_range.split('-'))
            sessions = [f'ses-{i:02d}' for i in range(start, end + 1)]
            print(f"Using session range: {args.session_range} -> {sessions}")
        except ValueError:
            print(f"Error: Incorrect session-range format: {args.session_range}")
            print("Correct format example: 1-10")
            sys.exit(1)
    else:
        # Use the original sessions parameter
        sessions = args.sessions if isinstance(args.sessions, list) else [args.sessions]
    return sessions

def process_subject_session(sub, session, args, preproc_dir, results_dir, glm_types, glm_betas):
    """Process a single session for a single subject"""
    print(f"\n{'='*50}")
    print(f"processing: {sub}, session: {session}")
    print(f"{'='*50}")
    
    # Subject name processing (NSD data requires specific conversion, others keep original name)
    sub_recon_name = sub.replace("sub-", "sub")
    used_glm = glm_types[args.glm_type]
    used_beta = glm_betas[used_glm]
    
    # Core path definitions
    roi_path = join(preproc_dir, sub, 'ROIs')
    run_func_path = join(preproc_dir, sub, session, 'run-01')
    reg_output_path = join(preproc_dir, sub, 'reg_output')
    
    # Check if required paths exist
    required_paths = [roi_path, run_func_path, reg_output_path]
    for path in required_paths:
        if not exists(path):
            print(f"Error: Path does not exist: {path}")
            return False
    
    # Surface mask paths
    mask_lh = join(roi_path, 'brain_mask.self.lh.nii.gz')
    mask_rh = join(roi_path, 'brain_mask.self.rh.nii.gz')
    
    # Functional image paths and loading
    func_downsample = join(run_func_path, 'f_downsampled.nii.gz')
    if not exists(func_downsample):
        print(f"error: func_file not found: {func_downsample}")
        return False
    
    func_img = nib.load(func_downsample)
    func_affine = func_img.affine
    
    # Registration files paths
    reg_file = join(reg_output_path, 'register.dof6.dat')
    reg_file_downsampled = join(reg_output_path, 'register.downsampledfunc.dof6.dat')
    
    # Check if registration files exist
    if not exists(reg_file) or not exists(reg_file_downsampled):
        print(f"Error: Registration files do not exist")
        print(f"  {reg_file}: {exists(reg_file)}")
        print(f"  {reg_file_downsampled}: {exists(reg_file_downsampled)}")
        return False
    
    # Result output paths
    surf_out_dir = join(results_dir, sub, 'nativesurface', used_glm)
    beta_out_dir = join(results_dir, sub, 'beta', used_glm)
    fs_out_dir = join(results_dir, sub, args.fsaverage, used_glm)

    # Create output folders
    for folder in [surf_out_dir, beta_out_dir, fs_out_dir]:
        if not exists(folder):
            os.makedirs(folder, exist_ok=True)
            print(f"create folders: {folder}")
    
    session_num = session.split('-')[1]
    # Beta data file path
    beta_vol_path = join(beta_out_dir, f'beta{session_num}.nii.gz')

    # Surface data paths
    surf_lh = join(surf_out_dir, f'lh.betas_session{session_num}.nii.gz')
    surf_rh = join(surf_out_dir, f'rh.betas_session{session_num}.nii.gz')
    
    # Set output filenames based on fsaverage parameter
    if args.fsaverage == 'fsaverage5':
        fs_suffix = 'fs5'
    else:
        fs_suffix = 'fs'
    
    fs_lh = join(fs_out_dir, f'lh.betas_session{session_num}.{fs_suffix}.nii.gz')
    fs_rh = join(fs_out_dir, f'rh.betas_session{session_num}.{fs_suffix}.nii.gz')
    fs_lh_sm = join(fs_out_dir, f'lh.betas_session{session_num}.{fs_suffix}.sm.nii.gz')
    fs_rh_sm = join(fs_out_dir, f'rh.betas_session{session_num}.{fs_suffix}.sm.nii.gz')
    
    # Generate volume beta file (if it does not exist)
    if not exists(beta_vol_path):
        print(f"create beta volume file: {beta_vol_path}")
        try:
            # Load beta data (needs adjustment based on actual data path)
            beta_data_path = join(f'/cy/data/GLMsingle_outputs{name}/', sub, 'func1pt8mm', session, used_beta)

            if exists(beta_data_path):
                beta_data = np.load(beta_data_path, allow_pickle=True).item()['betasmd']
                vol_img = nib.Nifti1Image(beta_data, affine=func_affine)
                nib.save(vol_img, beta_vol_path)
                print(f"create sucessfullly: {beta_vol_path}")
            else:
                print(f"Warning: not found beta file: {beta_data_path}")
                print("please check the path")
        except Exception as e:
            print(f"fail: create beta volume: {e}")
            return False
    else:
        print(f"skip existed beta volume file: {beta_vol_path}")
    
    # Generate surface masks (if they do not exist)
    if not exists(mask_lh):
        print("Generating left hemisphere surface mask...")
        func_1vol = join(run_func_path, 'f_skip_stc_mc_fm_1vol.nii.gz')
        cmd_lh = (f"mri_vol2surf --mov {func_1vol} "
                  f"--reg {reg_file} --trgsubject {sub_recon_name} "
                  f"--interp nearest --projfrac 0.5 --hemi lh --o {mask_lh} --noreshape --cortex")
        if run_command(cmd_lh):
            cmd_bin_lh = f"mri_binarize --i {mask_lh} --min 0.00001 --o {mask_lh}"
            run_command(cmd_bin_lh)
    
    if not exists(mask_rh):
        print("Generating right hemisphere surface mask...")
        func_1vol = join(run_func_path, 'f_skip_stc_mc_fm_1vol.nii.gz')
        cmd_rh = (f"mri_vol2surf --mov {func_1vol} "
                  f"--reg {reg_file} --trgsubject {sub_recon_name} "
                  f"--interp nearest --projfrac 0.5 --hemi rh --o {mask_rh} --noreshape --cortex")
        if run_command(cmd_rh):
            cmd_bin_rh = f"mri_binarize --i {mask_rh} --min 0.00001 --o {mask_rh}"
            run_command(cmd_bin_rh)
    
    # Volume to Surface processing
    if not exists(surf_lh):
        print("Executing Volume to Surface (left hemisphere)...")
        cmd_vol2surf_lh = (f"mri_vol2surf --mov {beta_vol_path} "
                          f"--reg {reg_file_downsampled} --trgsubject {sub_recon_name} "
                          f"--interp trilin --projfrac 0.5 --hemi lh --o {surf_lh} --noreshape --cortex")
        run_command(cmd_vol2surf_lh)
    
    if not exists(surf_rh):
        print("Executing Volume to Surface (right hemisphere)...")
        cmd_vol2surf_rh = (f"mri_vol2surf --mov {beta_vol_path} "
                          f"--reg {reg_file_downsampled} --trgsubject {sub_recon_name} "
                          f"--interp trilin --projfrac 0.5 --hemi rh --o {surf_rh} --noreshape --cortex")
        run_command(cmd_vol2surf_rh)
    
    # Surface data transformation to standard template
    if not exists(fs_lh):
        print(f"Transforming to {args.fsaverage} template (left hemisphere)...")
        cmd_surf2fs_lh = (f"mri_surf2surf --sval {surf_lh} --srcsubject {sub_recon_name} "
                         f"--trgsubject {args.fsaverage} --hemi lh --tval {fs_lh} --cortex")
        run_command(cmd_surf2fs_lh)
    
    if not exists(fs_rh):
        print(f"Transforming to {args.fsaverage} template (right hemisphere)...")
        cmd_surf2fs_rh = (f"mri_surf2surf --sval {surf_rh} --srcsubject {sub_recon_name} "
                         f"--trgsubject {args.fsaverage} --hemi rh --tval {fs_rh} --cortex")
        run_command(cmd_surf2fs_rh)
    
    # Smoothing process
    if not exists(fs_lh_sm):
        print(f"Surface smoothing (left hemisphere, FWHM={args.surf_fwhm})...")
        cmd_smooth_lh = (f"mris_fwhm --s {args.fsaverage} --hemi lh --smooth-only "
                        f"--i {fs_lh} --fwhm {args.surf_fwhm} --o {fs_lh_sm} --cortex")
        run_command(cmd_smooth_lh)
    
    if not exists(fs_rh_sm):
        print(f"Surface smoothing (right hemisphere, FWHM={args.surf_fwhm})...")
        cmd_smooth_rh = (f"mris_fwhm --s {args.fsaverage} --hemi rh --smooth-only "
                        f"--i {fs_rh} --fwhm {args.surf_fwhm} --o {fs_rh_sm} --cortex")
        run_command(cmd_smooth_rh)
    
    print(f"Completed processing for subject {sub} session {session}")
    return True

def main():

    args = parse_arguments()
    
    if isinstance(args.sub, str):
        args.sub = [args.sub]
    
    # New: Process session arguments
    sessions = process_session_arguments(args)
    
    # Set environment variables
    setup_environment()
    
    # Get path configurations
    preproc_dir, results_dir = get_paths(args.datatype)
    
    # GLM type mapping
    glm_types = ['betas_fithrf', 'betas_fithrf_GLMdenoise_RR']


    glm_betas = {'betas_fithrf': 'TYPEB_FITHRF.npy', 'betas_fithrf_GLMdenoise_RR': 'TYPED_FITHRF_GLMDENOISE_RR.npy'}
    
    # Print configuration information
    print("="*60)
    print("Surface data processing configuration:")
    print(f"  Subject list: {args.sub}")
    print(f"  Session list: {sessions}")
    print(f"  GLM type: {glm_types[args.glm_type]} (index: {args.glm_type})")
    print(f"  Standard template: {args.fsaverage}")
    print(f"  Data type: {args.datatype}")
    print(f"  Smoothing parameter: {args.surf_fwhm}")
    print("="*60)
    
    # Process all subject and session combinations
    total_tasks = len(args.sub) * len(sessions)
    current_task = 0
    failed_tasks = []
    
    for sub in args.sub:
        for session in sessions:
            current_task += 1
            print(f"\nProgress: {current_task}/{total_tasks}")
            
            success = process_subject_session(
                sub, session, args, preproc_dir, results_dir, glm_types, glm_betas
            )
            
            if not success:
                failed_tasks.append((sub, session))
                print(f"Failed: {sub} - {session}")

    print("\n" + "="*60)
    print("process down!")
    print(f"total tasks: {total_tasks}")
    print(f"sucess: {total_tasks - len(failed_tasks)}")
    print(f"failed_tasks: {len(failed_tasks)}")
    
    if failed_tasks:
        print("\nfailed_tasks:")
        for sub, session in failed_tasks:
            print(f"  - {sub} {session}")
        sys.exit(1)
    else:
        print("all tasks haved processed!")

if __name__ == "__main__":
    main()