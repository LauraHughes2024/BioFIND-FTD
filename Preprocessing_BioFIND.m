
%% Pre-Processing pipeline for BioFIND-FTD data set

% A multi-site, multi-participant magnetoencephalography resting-state
% dataset to study FTLD: The BioFIND-FTD dataset
%
% This script contains preprocessing steps for reproducing BioFIND data paper results

% LEH 2026 

% SPM25 used for:
% 1.  convert, 
% 2.  downsample to 500Hz
% 3.  zapline (https://github.com/MariusKlug/zapline-plus?googsrc=ai-uk); doi: 10.1002/hbm.25832
% 4.  Filter  [0.5 150]
% OSL +SPM12 used for artefacts, epoching and removing bad trials

% 'sub-Sub0140' - needed a manual conversion to SPM because it has empty EEG channels. 


clear
% ==========================================================================
% Set paths
addpath (genpath('/home/lh01/ALL_WORK_FILES/SPM_2025/spm/'))

% ==========================================================================

BASE_BIDS_DIR                        = '/imaging/rowe/FTLD_rsMEG/Release/';
OUTDIR                               = fullfile(BASE_BIDS_DIR, 'derivatives', 'meg_derivatives/');
cd (OUTDIR)

% select participants
All_subjs                            = [1:189]; % LEH
do_notdo_subjs                       = [4, 8, 24, 168 ]; % bad Maxfilter 4 and 24 have repeats we can use
nonbvPSP                             = [28, 87, 89, 100, 110] ;
excludeformovement_subs              = [31 57 64 65 73 86 92 98 100 105] ; %Thse were noisy but not removed
repeat_subjs                         = [29, 35, 34, 4, 40, 41, 45, 50, 24 ];

do_subjs                             = find(~ismember(All_subjs, [do_notdo_subjs repeat_subjs  nonbvPSP] ) ); %remove participant numbers
participant_id                       = dir('sub*'); participant_id = participant_id(do_subjs);
n_subjs                              = length(participant_id);

participant_id  = dir('sub*'); participant_id = participant_id(do_subjs);

%=======================================================================
%% Set parfor
% Matlab pool

ParType = 0;  % Fun on Login machines (not generally advised!)
%ParType = 1;   % Run  call on Compute machines using spmd (faster)
% ParType = 2;   % Run on multiple Compute machines using parfar (best, but less feedback if crashes)

% open matlabpool if required
% matlabpool close force CBU_Cluster  delete(gcp("nocreate")); %close all parallel pools
if ParType
    NumWorkers = 11
    P = cbupool(NumWorkers);
    P.SubmitArguments = sprintf('--ntasks=%d --mem-per-cpu=8G --time=12:00:00 ',NumWorkers);
    parpool(P,NumWorkers)
end

%==========================================================================
% % Processing switches

dospmconvert    = 0;
dodown          = 0;
doZapline       = 0;
dofilter        = 0;
dooslartefact1  = 0;
doepochs        = 0;
dooslartefact2  = 0;
checkfiles      = 0; % saves n. of epochs, bad trials, bad chans etc for checking
deletemyfiles   = 0; %delete redundant files created by SPM



% dodown      = 0; % Downsample
% dofilter    = 0; % Filter
% donotch     = 0; % Notch filter
% doartefact  = 0; % Artefact rejection,
% doica       = 0; % Run ICA
% doepoch     = 0; % Epoch
% doartefact2 = 0; % Second artefact rejection
% dorename    = 0; % Rename files to something sensible
% %============================================================================
% % Parameters
% basefile       = 'transdef'; %Maxfilter output to preprocess
% pads           = [0 0]; % extra padding to allow lowpass filtering, for visualisation only [-100 100]
% epoch_length   = 1000; % epoch length in ms
% filtwindow     = [0.1 100]; % Filter window
% drate          = 500; % Downsampling rate
% PCdim          = 60; % Number of PCs for ICA
% sampletime     =10; % time segment to visualise in IC time series
% samprate       =1000; %sampling rate in Hz
% ref_chans      = {'VEOG', 'HEOG', 'ECG'}; % external references for ICA
% mods           = {'MEGMAG','MEGPLANAR','EEG'}; % modalities
% ses_nam        = 2;
%==========================================================================
%==========================================================================
do_basic_preproc_steps = 0 ;
if do_basic_preproc_steps

%% set up folders; meg_2 is for the zapline preprocessed data
for sub = 1:length(do_subjs)
    sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2');
    if exist(sub_dir_meg)~= 7; mkdir(sub_dir_meg); end
end


%% convert

if dospmconvert
    S                = [];
    S.reviewtrials   = 0;
    S.channels       = 'all';
    S.continuous     = 1;
    S.checkboundary  = 1; %do not read across breaks in file

    for sub = 1:length(do_subjs)
        % NB sub 140 (n=125) has empty eeg channels which makes convert fail.
       
        sub_dir_meg       = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg');
        cd(sub_dir_meg);
        S1 = S;
        S1.outfile        = strcat(sub_dir_meg, '_2/','C');
        S1.dataset        = spm_select('FPList', sub_dir_meg, '.*sss\.fif$');
        S1. Subname       = participant_id(sub).name;
        D                 = spm_eeg_convert(S1);
    end
end

%==============================================
% %           downsample to 500 Hz

if dodown
    S = [];
    S.method = 'downsample';
    S.fsample_new = 500;

    parfor sub = 1:length(do_subjs)
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);
        S1 = S;
        S1.D = spm_select('FPList', sub_dir_meg, '^C.mat');
        D = spm_eeg_downsample(S1);
    end

end
%==============================================
% %           Zapline
if doZapline
    clear D
    addpath /imaging/rowe/users/lh01/ownmatlab/zapline-plus-main/
    for sub = 1:length(do_subjs) %parfor

        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);
        zapfile_name = spm_select('FPList', sub_dir_meg, 'ZaplineInfo.mat') ;

        data_meg_cleaned = [];  zaplineConfig = [];  analyticsResults = [];
        D= [];  D2= []; data_meg= [] ;

        if length(zapfile_name) <10
            D =  spm_eeg_load( spm_select('FPList', sub_dir_meg, '^dC.mat') ) ;

            mags            = find(strcmp(chantype(D),'MEGMAG')) ; %
            grads           = find(strcmp(chantype(D),'MEGPLANAR')) ;%
            allmegchans     = sort([mags grads]);
            data_meg        = D(allmegchans, :);
            srate           = 500 ;% ds


            % default of min freq == 17, increased max to include 100hz mains
            [data_meg_cleaned, zaplineConfig, analyticsResults, plothandles] = ...
                clean_data_with_zapline_plus(data_meg,srate, 'minfreq', 17, 'maxfreq', 115, 'plotResults', 0) ;
            %D2 = D;
            D(allmegchans,:) = data_meg_cleaned ;

            % save 'zdC.mat', 'D'
            D.save

            ZapStruct = struct("Zap1",zaplineConfig, "Zap2", analyticsResults)
            save ("ZaplineInfo.mat", "-fromstruct", ZapStruct) ;

        end
    end
end

%=============================================Filter=======================
if dofilter
    filtwindow    = [0.5 150]; % Filter window;
    low          = filtwindow(2); %150
    high         = filtwindow(1); %0.5
    S.type       = 'butterworth';
    S.order      = 5;

    for sub = 1:length(do_subjs) %parfor
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);
        filterdone         = spm_select('FPList', sub_dir_meg, '.*ffdC.mat$');

        if length(filterdone) < 10
            S            = [];
            S.D          = spm_select('FPList', sub_dir_meg, '^dC.mat') ;
            S.band       = 'high';
            S.freq       = high;
            D            = spm_eeg_filter(S);
            %==============================
            S= [];
            S.D         = spm_select('FPList', sub_dir_meg, '^fdC.mat');
            S.band      = 'low';
            S.freq      =  low;
            D          = spm_eeg_filter(S);
        end
    end
end

%=============================== OSL Artefact detection 1==================
addpath (genpath('/imaging/rowe/users/lh01/osl/'))
if dooslartefact1

    parfor sub = 1:length(do_subjs)
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);

        filename         = spm_select('FPList', sub_dir_meg, '.*ffdC.mat');
        D                = spm_eeg_load(filename);
        try
            D2=osl_detect_artefacts(D,'modalities',{'EEG','MEGMAG','MEGPLANAR'});
        catch
            D2=osl_detect_artefacts(D,'modalities',{'MEGMAG','MEGPLANAR'});
        end
        D=D2;
        D.save;
    end
end


%   %================================  Epoch 1sec =========================

if doepochs
    parfor sub = 1:length(do_subjs) %parfor
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);

        epochdone         = spm_select('FPList', sub_dir_meg, '^effdC.mat');
        if length(epochdone) < 10

            S= [];
            S.D          = spm_select('FPList', sub_dir_meg, '^ffdC.mat');
            S.trialength = 1000;
            S.bc         = 0;
            D            = spm_eeg_epochs(S);
        end
    end
end
%================================RUN OSL Artefact on Epoched data
% second artefact to remove any extra 
if dooslartefact2
    parfor sub = 1:length(do_subjs)
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);

        D           = spm_eeg_load(spm_select('FPList', sub_dir_meg, '^effdC.mat'));
        D2          = osl_detect_artefacts(D,'modalities',{'MEGMAG','MEGPLANAR'});
        D           = D2;
        D.save
        S           =[];
        S.D         = spm_select('FPList', sub_dir_meg, '^effdC.mat');
        D          = spm_eeg_remove_bad_trials(S);
        D.save
    end
end

delete(gcp("nocreate")); %close all parallel pools


if checkfiles
    allepochs = [];     preoslepochs = [];     badepochs = [];
    for sub = 1:length(do_subjs)
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);

        clear D1; clear D2
        D1           = spm_eeg_load(spm_select('FPList', sub_dir_meg, '^reffdC.mat'));
        FTLDFind_Datacheck{sub}.Epoch_Dsize = size(D1) ;
        D2          = spm_eeg_load(spm_select('FPList', sub_dir_meg, '^effdC.mat'));
        FTLDFind_Datacheck{sub}.preosl_Dsize = size(D2) ;
        allepochs = [allepochs size(D1,3)] ;
        preoslepochs = [preoslepochs size(D2,3)] ;
        badepochs = [badepochs (size(D2,3)-size(D1,3)) ] ;
    end

     cd('/imaging/rowe/FTLD_rsMEG/Results')
     save epochdetails allepochs preoslepochs badepochs FTLDFind_Datacheck
end

end
%============================================Delete all redundant files
if deletemyfiles
    for sub = 1:length(do_subjs)
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        cd(sub_dir_meg);

        % delete(spm_select('FPList', sub_dir_meg, '^reffzdC.dat'));
        %  delete(spm_select('FPList', sub_dir_meg, '^reffzdC.dat'));

        delete(spm_select('FPList', sub_dir_meg, '^effzdC.mat'));
        delete(spm_select('FPList', sub_dir_meg, '^ffzdC.mat'));
        delete(spm_select('FPList', sub_dir_meg, '^fzdC.mat'));
        delete(spm_select('FPList', sub_dir_meg, '^zdC.mat'));
       % delete(spm_select('FPList', dir, '^dC.mat'));

        delete(spm_select('FPList', sub_dir_meg, '^effzdC.dat'));
        delete(spm_select('FPList', sub_dir_meg, '^ffzdC.dat'));
        delete(spm_select('FPList', sub_dir_meg, '^fzdC.dat'));
        delete(spm_select('FPList', sub_dir_meg, '^zdC.dat'));
       % delete(spm_select('FPList', dir, '^dC.dat'));

       % leaving reffzdC.mat and C.mat
    end
end


%% ***** ********** *********  ***** ********** *********  ***** ********** 
%                         Coregistration & forward model
% NB the fiducials from the MRI were completred manually and unfortunately
% coordinatesd not saved. A fids file can be created before running this
% section. subfids can be loaded for each participant: S.sMRIfid = subfids;

% ***** SET Flags *********
docoreg = 1;%
forwardmodelflag =1; %create fwd model
doinvert = 0; %invert, set up for Loreta, dont need now though.# or use group inversion
doinv_results = 0;
createnewlabels =1;
imcalconimag =0;
datatypes={'MEGPLANAR', 'MEG'};


if forwardmodelflag
    val = 1 ;%i.e. first inversion
    %inv_mods = {'MEG';'MEGPLANAR';'EEG'};   % Fusion of mulitple modalities
    inv_mods = {'MEG'; 'MEGPLANAR'};   % Fusion of MEG, not including EEG
    inv_typ = 'LOR';    % Not inverting here
    mesh_size = 2
    use_headshape = 1;

     for sub = 1:length(do_subjs)
        sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1', 'meg_2/');
        sub_dir_mri               = fullfile('/imaging/rowe/FTLD_rsMEG/Release', participant_id(sub).name, 'ses-meg1', 'anat/');
        cd(sub_dir_meg);
        clear D
        D = spm_eeg_load(spm_select('FPList', sub_dir_meg, '^reffdC.mat'));

        try D.inv{1} %does it exist
        catch

            % forward model and inverse options
            D.val = val;
            D.inv{val}.date    = strvcat(date,datestr(now,15));
            D.inv{val}.comment = {sprintf('%s_%s',inv_typ,char(inv_mods)')};    % remember inversion type and sensor configuration

            D.inv{val}.datareg(1).modality = 'MEG';
           
            S.sMRI =  dir(fullfile(sub_dir_mri, '*.nii')); 

            S.sMRIfid = subfids; % Create and load subfinds in advance. For the paper it was done manually.
            S.msize = 2; %normal

            S.template = 0 ;% 1 - input is a template (for EEG)
            S.useheadshape = 1; % - 1 use headshape matching 0 - don't

            D  = spm_eeg_inv_mesh_ui(D, D.val, S.sMRI,2)
            save(D);

            newmrifid = D.inv{val}.mesh.fid;
            newmrifid.fid.label = {'Nasion',    'LPA' ,   'RPA'};
            newmrifid.fid.pnt = subfids ; %[S.sMRIfid(1:3); S.sMRIfid(4:6); S.sMRIfid(7:9)];

            D = spm_eeg_inv_datareg_ui(D, D.val, D.fiducials, newmrifid, 1 ); %%
            save(D);

            %% forward model

            % if no eeg
            D.inv{val}.datareg(1).modality = 'MEG';
            D.inv{val}.forward = [];
            D.inv{val}.forward(1).voltype = 'Single Shell';

            D = spm_eeg_inv_forward(D, D.val); %script edited

            D.fwdmodelcompleted = 1;
            save(D);

        end %%try do inv


    end
end



