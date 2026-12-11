
% Beamformer; DK atlas ; Conn measures
% LEH March 2026

% For metrics and tests see: Conn_BCT.m

clear
% step 1: osl_example_beamforming
% step 2: osl_example_roinets_2_manual

% Set paths
% addpath (genpath('/SPM_2025/spm/'))
% addpath (genpath('/osl/'))


%% Matlab pool stuff
ParType = 0;     % Fun on Login machines (not generally advised!)%
% ParType = 1;   % Run maxfilter call on Compute machines using spmd (faster)
% ParType = 2;   % Run on multiple Compute machines using parfar (best, but less feedback if crashes)

% open matlabpool if required
% delete(gcp("nocreate")); %close all parallel pools
% matlabpool close force CBU_Cluster
if ParType
    NumWorkers = 11
    P = cbupool(NumWorkers);
    P.SubmitArguments = sprintf('--ntasks=%d --mem-per-cpu=8G --time=12:00:00 ',NumWorkers);
    parpool(P,NumWorkers)
end

clear all



% ==========================================================================
% Directories
BASE_BIDS_DIR                        = '/FTLD_rsMEG/Release/';
OUTDIR                               = fullfile(BASE_BIDS_DIR, 'derivatives', 'meg_derivatives/');
cd (OUTDIR)

osldir = '/osl/' ;
outDir =  fullfile(BASE_BIDS_DIR, 'derivatives', 'meg_derivatives/OSL_ROINets_Conn_DKatlas'); %results directory
Results_dir = '/FTLD_rsMEG/Results' ;

% select participants
All_subjs                            = [1:189]; % 
do_notdo_subjs                       = [4, 8, 24, 168 ]; % bad Maxfilter 4 and 24 have repeats we can use
nonbvPSP                             = [28, 87, 89, 100, 110] ;
excludeformovement_subs              = [31 57 64 65 73 86 92 98 100 105] ; %none removed as yet but these are noisy
repeat_subjs                         = [29, 35, 34, 4, 40, 41, 45, 50, 24 ];
do_subjs                             = find(~ismember(All_subjs, [do_notdo_subjs repeat_subjs  nonbvPSP] ) );
notdo_subs                           = find(ismember(All_subjs, [do_notdo_subjs repeat_subjs  nonbvPSP] ) );

bvFTD_num = [2	3	5	13	14	15	17	21	22	23	30	31	32	33	36	37	38	42	48	52	53	86	88	90	91	92	93	94	95	96	97	98	99	101	102	104	105	106	107	108	109	111	112	103];
PSP_num =   [1	6	7	9	10	11	12	16	18	19	20	25	26	27	39	43	44	46	47	49	51	54	55	56	57	58	59	60	61	62	63	64	65	66	67	68	69	70	71	72	73	75	76	77	78	79	80	81	82	83	84	85] ;
Con_num =   [113 114	115	116	117	118	119	120	121	122	123	124	125	126	127	128	129	130	131	132	133	134	135	136	137	138	139	140 141	142	143	144	145	146	147	148	149	150	151	152	153	154	155	156	157	158	159	160	161	162	163	164	165	166 167	169	170	171	172	173	174	175	176	177	178	179	180	181	182	183	184	185	186	187	188	189] ;

do_subjs =[Con_num bvFTD_num PSP_num]  
Nsub = length(do_subjs) ;

participant_id                       = dir('sub*'); 
participant_id                       = participant_id(do_subjs);
n_subjs                              = length(participant_id);

% ******************************************************************
% *******************    Set up dir and filenames   ****************
% ******************************************************************

for sub=1:n_subjs
   %set up dir
   sub_dir_meg               = fullfile(OUTDIR, participant_id(sub).name, 'ses-meg1/meg_2');
   cd(sub_dir_meg);   %   D           = spm_eeg_load(spm_select('FPList', sub_dir_meg, '^effdC.mat'));
   My_Sub{sub}.megpath   = sub_dir_meg ;
   My_Sub{sub}.data_dir   = strcat( sub_dir_meg,'/BF_OSL/');
 

   %set up files
   My_Sub{sub}.BFfile = spm_select('FPlist', sub_dir_meg, '^reffdC.mat')  ;

   if length(My_Sub{sub}.BFfile ) < 10 %sub 140
       My_Sub{sub}.BFfile = spm_select('FPlist', sub_dir_meg, '^preffdC.mat')  ;
   end   

end


%% Check all montages - want everyone to have the same number or remove older tries / unwanted montages
% unecessary unless you have already run different parcellations / montages etc

remove__montages = 0; % not necessary
if remove__montages
    for sub=1:n_subjs
       
            clear D
            cd(  My_Sub{sub}.megpath )
            
            D =  spm_eeg_load( My_Sub{sub}.BFfile  ) ;  % spm_eeg_load('BF_caeMfdtc_act1_trans_meg19_0115.mat')
            has_montage(D) % lists all the montages. should be 3 after BF
            
            % delete extra source montages
            pp = D.montage('getnumber')
            if pp>0
            for abc = 1:pp
                D = D.montage('switch',abc) %switch to source space mont
                montname{abc} = D.montage('getname')
            end
            
            % remove parcellated
            for abc = pp:-1:1 %reverse order
                if strcmp(montname{abc}, 'Parcellated - Source space (MEG) with weights normalisation, class 1 - normalised_sensors') || ...
                    strcmp(montname{abc}, 'Parcellated - Source space (MEGPLANAR) with weights normalisation, class 1 - normalised_sensors')
                    D = montage(D, 'remove', abc)
                end
            end
            
            %remove all
            for abc = pp-1:-1:1 %reverse order
                  D = montage(D, 'remove', abc)
            end

            pp = D.montage('getnumber') % any left?
            if pp>0
            D = montage(D, 'remove', 1)
            end
            D.save
            end
    end
end

%% *********  step 1: beamform data ***************
% Beamformer creates 3559 channels, one for each voxel in the 8mm grid in
% template MNI152_T1_8mm_brain.nii.gz'
% edit line 89 in /imaging/rowe/users/lh01/osl/spm12/toolbox/spm-beamforming-toolbox/bf_sources.m
doBF2 = 0; 
if doBF2    
    
    BF_Mask_file = fullfile(osldir,'std_masks','MNI152_T1_8mm_brain.nii.gz');
    BF_Mask = nii.load(BF_Mask_file);
    p = parcellation(BF_Mask_file);
    mni_coords = p.template_coordinates;
        
    S = struct;
    S.modalities = {'MEGPLANAR' 'MEGMAG'}; %to combine
    S.fuse = 'meg';
    S.timespan          = [-Inf Inf]; 
    S.pca_order         = 70;
    S.type              = 'Scalar';
    S.inverse_method    = 'beamform';
    S.prefix            = '';
    S.dirname           = 'BF_OSL';

    %p = parcellation(8); 
    
    do_normalise_sensor_data = 0;
    if do_normalise_sensor_data
        for sub1=1:Nsub %parfor

            % clear D %not with parfor
            cd(  My_Sub{sub1}.megpath)
            D = spm_eeg_load(My_Sub{sub1}.BFfile) %
            m     = D.montage('getnumber');
            D = D.montage('switch',0);

            if m < 1 % if it hasnt been run already
                % normalise MEG and MEGplanar
                Sn=[];
                Sn.D = D;
                Sn.modalities = {'MEGPLANAR' 'MEGMAG'}; %to combine
                Sn.pca_dim = 70; %probably ~70
                Sn.datatype='neuromag';
                Sn.do_plots=false;
                [D pcadim] = osl_normalise_sensor_data(Sn);
                D.save
            end
        end
    end

    for sub1=1:Nsub %parfor

        % clear D

        cd(  My_Sub{sub1}.megpath)
        D = spm_eeg_load(My_Sub{sub1}.BFfile) %

        m     = D.montage('getnumber');

        if m < 3 %
            %  bf settings
            %  3,named: "Source space (MEG) with weights normalisation, class 1 - normalised_sensors"
            D = osl_inverse_model(D,mni_coords,S);
            D.save
            % has_montage(D) %%check BF
        end
    end
        
end




% ******************************************************************
%% ************* Step 2 Run Parcellation ***************************

% First, we will load an SPM object containing our data, and select a parcellation
% for the analysis

% aal = ft_read_atlas(spatial_basis_file); %only works with freesurfer
%compute a timecourse for each parcel. Parcelation needs to be binary and
%nonoverlapping

spatial_basis_file = fullfile(osldir,'parcellations','dk_cortical.nii.gz'); %68 regions
spatial_basis = nii.load(spatial_basis_file);
size(spatial_basis)
p = parcellation(spatial_basis_file) ;

size(p.binarize) % Binarize the voxel assignments
size(p.to_matrix(p.binarize)) % Reshape from volume to matrix representation

% Settigns for the connectivity matrix
Settings = struct();
Settings.timeRange                = [-Inf Inf] ;            %this is for epoched data
Settings.spatialBasisSet          = spatial_basis_file  ;   % a binary file which holds the voxel allocation for each ROI - voxels x ROIs
Settings.gridStep                 = 8; % mm                 % resolution of source recon and nifti parcellation file
Settings.Regularize.do            = false;                  % use regularization on partial correlation matrices using the graphical lasso.
Settings.Regularize.path          = logspace(-9,2,80);      % This specifies a single, or vector, of possible rho-parameters controlling the strength of regularization.
Settings.Regularize.method        = 'Friedman';             % Regularization approach to take. {'Friedman' or 'Bayesian'}
Settings.Regularize.adaptivePath  = true;                   % adapth the regularization path if necessary
Settings.leakageCorrectionMethod  = 'closest';              %'pairwise'; %'closest';             % choose from 'closest', 'symmetric', 'pairwise' or 'none'.
Settings.nEmpiricalSamples        = 8;                      % convert correlations to standard normal z-statistics using a simulated empirical distribution, this many repetitions
Settings.ARmodelOrder             = 1;                      % We tailor the empirical data to have the same temporal smoothness as the MEG data.
Settings.EnvelopeParams.windowLength = 2 ; %0.5 ;%2; % s    % sliding window length for power envelope calculation. See Brookes 2011, 2012 and Luckhoo 2012.
Settings.EnvelopeParams.useFilter    = true;                % use a more sophisticated filter than a sliding window average
Settings.EnvelopeParams.takeLogs  = true;                   % perform analysis on logarithm of envelope. This improves normality assumption
Settings.frequencyBands           ={[8 12] , [14 30] , [30 48] [ ]};  % a set of frequency bands for filtering prior to analysis. Set to empty to use broadband
Settings.timecourseCreationMethod = 'spatialBasis';        % 'PCA',  'peakVoxel' or 'spatialBasis'
Settings.outputDirectory          = outDir;
Settings.groupStatisticsMethod    = 'fixed-effects';       % 'mixed-effects' or 'fixed-effects'
Settings.FDRalpha                 = 0.05;                  % false determination rate significance threshold

Settings.SaveCorrected            = struct('timeCourses',   true, ...  % save corrected timecourses
    'envelopes',     false,  ...  % save corrected power envelopes
    'variances',     false);     % save mean power in each ROI before correction



% look at atlas
lookatatlas = 0;
if lookatatlas
    
    % look at parcellation
    figure
    scatter3(p.template_coordinates(:,1),p.template_coordinates(:,2),p.template_coordinates(:,3))
    axis equal
    set(gca,'View', [-117.5000   26.8000])
    xlabel('X'); ylabel('Y'); zlabel('Z');
    
    c = p.roi_centers;
    c(1:3,:)
    hold on
    scatter3(c(:,1),c(:,2),c(:,3),50,'ro','filled')
    
    p.plot
    
end

%Make sure the file is on the correct montage
swap_montage = 0;
if swap_montage
 for sub1=1:Nsub

            % clear D
            cd(  My_Sub{sub1}.megpath )
            D =  spm_eeg_load( My_Sub{sub1}.BFfile  ) ;  % spm_eeg_load('BF_caeMfdtc_act1_trans_meg19_0115.mat')
            % find right montage to switch to: here, source'
            has_montage(D)
            %function
            montparcell1 = getrightmontage(D,'Source') ;%*
            % *4 - Parcellated - Source space (MEG) with weights normalisation, class 1 - normalised_sensors (68 channels)
            % 3 - Source space (MEG) with weights normalisation, class 1 - normalised_sensors (3559 channels)
            D = D.montage('switch',3) ;%switch to source montage          
            D.save            
        end
end

%% ************* Run connectivity on ROIs ***************************
% run conn metrics on concatenated trial data, and use regularisation (bayesian)%

Do_calcconnmetrics2_step1 = 0;
if Do_calcconnmetrics2_step1
    %S = [];
    
    for sub=1:Nsub  

            cd (  My_Sub{sub}.megpath )
            cd( 'BF_OSL')
            
            S = [] ;
            S = Settings ;
            S.sessionName                   = {strcat('sub_', num2str(sub))};
            S.outputDirectory               = strcat(My_Sub{sub}.megpath, '/BF_OSL');
            DLIST = {My_Sub{sub}.BFfile} ;
         
            % NB LEH has edited 'run_individual_network_analysis' to 
            % run on concatenated epoched data 
            % NB if there is an error at 'hilbert' need to ensure matlab
            % version is correct and remove any fieldttrip external in path
            correlationMats = ROInets.run_network_analysis(DLIST,S);     
    end


    figurechecks= 0;
    if figurechecks
    % {1} alpha, {2} beta, {3} broadband
        figure
        subplot(1,2,1)
        imagesc(mean(correlationMats{1}.envCorrelation_z,3)+diag(nan(68,1)))
        axis square
        colorbar
        title('Envelope correlation')

        subplot(1,2,2)
        imagesc(mean(correlationMats{1}.envPartialCorrelation_z,3)+diag(nan(68,1)))
        axis square
        colorbar
        title('Envelope partial correlation ')

        figure
        p = parcellation(spatial_basis_file);
        [h_patch,h_scatter] = p.plot_network(mean(correlationMats{2}.envCorrelation,3),0.98);
        set(h_scatter,'SizeData',60) %et the size of all markers 
        % set(h_scatter,'SizeData',50*rand(68,1)) %et the size of each
        % marker independently but why would you do this...
        % osl_spinning_brain() osl_spinning_brain('example.mp4') %will save
        % this file. The spinning brain is very cool :) 
    end
        
    
end

%% ************  Side Step 4. calc freq power (can only do for each ROI if corrected time courses have been saved (nodeData) **************
% 1 power spectral density (PSD) for each ROI every 1Hz (using MATLAB’s ‘pwelch’ function) and averaged over epochs
% 2 calculated relative power be dividing each channels PSD by its summed power across freq
% 3 average relativ power over freq in alpha range to produce 39 features
% per person.

% D(68,751,379) ROI,time,epochs
Do_calcfreqpower = 1;
if Do_calcfreqpower

    % The data is ds by 2 (so fs = 250), but increase window len for a good
    % enough res for lower f (i.e. alpha)
    
    % PSD settings   
     fs = 500 ;%sample rate
     win_len_sec = 2; % 1 if epoched data
     win_len     = round(win_len_sec * fs);%number of time points in each window
     overlap     = round(0.5 * win_len); %round(win_len / 2)
     nfft        = 2^nextpow2(win_len); % NFFT is often power of 2 for efficiency

     %nfft = 250; % controlling frequency resolution:  frequency resolution is (fs/nfft). uses padding for this
   
    
    for sub=1:Nsub
            clear D
            clear sub_pwelch
            
            cd(  My_Sub{sub}.megpath )
            D =  spm_eeg_load( My_Sub{sub}.BFfile  ) ;
            
            % find correct monatge to switch to
            montparcell1 = getrightmontage(D,'normalised_sensors') % getrightmontage(D,'Parcellated')
            D = D.montage('switch',montparcell1) %switch to parcellation montage
            % or
            D = D.montage('switch',1) % switch to normalise sensors

            % data details and reshape to concatenate epochs
            fs = fsample(D) ;   myNsamples = nsamples(D) ;   mynTrials = ntrials(D);      Dsize = size(D,1);
            data_meg   = reshape(D(:, :, :), Dsize, myNsamples * mynTrials); %68 Roi or 306 channels ; 581 samples; n epochs
            
            % 1. power spectral density (PSD) for each ROI every 1Hz (using MATLAB’s ‘pwelch’ function) 
             pxx_all =[];
            for roinums = 1:Dsize
                 xx = data_meg(roinums,:); %
                [pxx,f] = pwelch(xx,hamming(win_len),overlap,nfft,fs);
                pxx_all = [pxx_all, pxx];
                sub_pwelch.roinums{roinums} = pxx; %
                sub_pwelch.f = f;
            end
            
            
            % 2 calculate relative power by dividing each channel’s PSD by its summed power across frequencies
            sub_pwelch.pxx = [sub_pwelch.roinums{:}]';
            sub_pwelch.sumpower = sum(sub_pwelch.pxx,2)  ;
            sub_pwelch.relpower = (sub_pwelch.pxx ./ sub_pwelch.sumpower) ; 
            % 3. calculate across freq bands
            sub_pwelch.relpower_alpha = mean(sub_pwelch.relpower(:,18:26),2) ; % use f as index of Freq
            sub_pwelch.relpower_beta= mean(sub_pwelch.relpower(:,26:63),2) ; %12-30
            sub_pwelch.relpower_gamma1= mean(sub_pwelch.relpower(:,63:94),2) ; %32-45Hz
            sub_pwelch.relpower_gamma2= mean(sub_pwelch.relpower(:,114:165),2) ; %55-80Hz
                        
            SubxGroup_pwelch{sub} = sub_pwelch; %store
            
            
            % plots
            doplots = 0
            if doplots
                figure; plot(f(3:100),10*log10(sub_pwelch.pxx(:,3:100))) %plots
                        
                xlabel('Frequency (Hz)')
                ylabel('PSD (dB/Hz)')
                title('sub_pwelch_power')
                
                figure; plot(f,10*log10(sub_pwelch.relpower)) %plots
                xlabel('Frequency (Hz)')
                ylabel('PSD (dB/Hz)')
                title('sub_pwelch_relpower')

                % short plot
                figure; plot(f(1:112),10*log10(sub_pwelch.relpower(:,1:112))) %plots
                xlabel('Frequency (Hz)')
                ylabel('PSD (dB/Hz)')
                title('sub_pwelch_relpower')

                 % **** all subs plot *****

                 cd Results_dir
                 load('AllSub_sensorspace_pwelch.mat')

                 Con_SubxGroup = SubxGroup_pwelch(1:length(Con_num)) ;
                 Bv_SubxGroup = SubxGroup_pwelch(1+length(Con_num):length(Con_num)+length(bvFTD_num));
                 PSP_SubxGroup = SubxGroup_pwelch(1+length([Con_num bvFTD_num]):length(Con_num)+length(bvFTD_num)+length(PSP_num));

                 f = SubxGroup_pwelch{1}.f ;
                 figure('Color', 'w'); % White background; 
                 hold
                 for abc = 1:size(Con_SubxGroup,2)
                     mean_allROI = mean(Con_SubxGroup{abc}.relpower,1) ;
                     Con_maxAlpha.amp{abc} = max(mean_allROI(12:34));
                     Con_maxAlpha.peak{abc} = f(find(mean_allROI==max(mean_allROI(12:34)))) ;
                     plot(f,10*log10(mean_allROI)) %plots
                 end
                 xlim([1 45]);                  ylim([-45 0]);
                 xlabel('Frequency (Hz)');      ylabel('PSD (dB/Hz)')
                 title('Controls pwelch relpower')

                 figure('Color', 'w'); % White background; 
                 hold
                 for abc = 1:size(Bv_SubxGroup,2)
                     mean_allROI = mean(Bv_SubxGroup{abc}.relpower,1);
                     Bv_maxAlpha.amp{abc} = max(mean_allROI(12:34));
                     Bv_maxAlpha.peak{abc} = f(find(mean_allROI==max(mean_allROI(12:34)))) ;
                     plot(f,10*log10(mean_allROI)) %plots
                 end
                 xlim([1 45]);  ylim([-45 0]);
                 xlabel('Frequency (Hz)');          ylabel('PSD (dB/Hz)')
                 title('bvFTD pwelch relpower')

                  figure('Color', 'w'); % White background; 
                  hold
                 for abc = 1:size(PSP_SubxGroup,2)
                     mean_allROI = mean(PSP_SubxGroup{abc}.relpower,1) ;
                     PSP_maxAlpha.amp{abc} = max(mean_allROI(12:34));
                     PSP_maxAlpha.peak{abc} = f(find(mean_allROI==max(mean_allROI(12:34)))) ;
                     plot(f,10*log10(mean_allROI)) %plots
                 end 
                 xlim([1 45]);  ylim([-45 0]);
                 xlabel('Frequency (Hz)');       ylabel('PSD (dB/Hz)')
                 title('PSP pwelch relpower')



% means
                mean([Con_maxAlpha.peak{:}]) 
                mean([Bv_maxAlpha.peak{:}]) 
                mean([PSP_maxAlpha.peak{:}]) 

                10*log10(mean([Con_maxAlpha.amp{:}]) )
                10*log10(mean([Bv_maxAlpha.amp{:}]) )
                10*log10(mean([PSP_maxAlpha.amp{:}]) )


                %%% OSL plots ***
                p.plot_activation(sub_pwelch.relpower_alpha);
                p.plot_activation(sub_pwelch.relpower_beta);
                p.plot_activation(sub_pwelch.relpower_beta-sub_pwelch_relpower_alpha);
                p.plot_activation(sub_pwelch.relpower_gamma1);
                p.plot_activation(sub_pwelch.relpower_gamma2);

                % plot parcel power
                ts = data_meg;
                ts = ft_preproc_bandpassfilter(ts, D.fsample, [55 80], 4, 'but','twopass','no'); 
                parcel_power = sum(abs(ts),2)/size(ts,2)/(D.time(end)-D.time(1));
                p.plot_activation(parcel_power);
                p.osleyes(parcel_power);
                
                p.plot_activation(parcel_power-parcel_power(1),0.1);
            end
        end
    
    cd    Results_dir
    save  AllSub_sensorspace_pwelch SubxGroup_pwelch;
    
end


%%% extra functions


function montparcell1= getrightmontage(D,monttype)

pp = D.montage('getnumber')
for abc = 1:pp
    D = D.montage('switch',abc) ;%switch mont
    montname{abc} = D.montage('getname')  ;
    if strfind(D.montage('getname'), monttype)
        montparcell1 = abc;
    end
end

end



% Removes any duplicate monatages. As earlier, unecessary unelss you have
% run multiple tries
function remove_extra_montages
    for sub=1:Nsub
       
            clear D
            cd(  My_Sub{sub}.megpath )
            
            D =  spm_eeg_load( My_Sub{sub}.BFfile  ) ;  % spm_eeg_load('BF_caeMfdtc_act1_trans_meg19_0115.mat')
            has_montage(D)
            % delete extra source montages
            pp = D.montage('getnumber')
            
            
            for abc = 1:pp
                D = D.montage('switch',abc) %switch to source space mont
                montname{abc} = D.montage('getname')
            end
            
            
            if  pp ==6 & strcmp(montname{5},montname{6})
                D = montage(D, 'remove', 6)
                D.save
            end
            
            
            if  pp > 3 & strcmp(montname{2},montname{4})
                D = montage(D, 'remove', 4)
                D.save
            end
            
            if  pp > 3 & strcmp(montname{1},montname{3})
                D = montage(D, 'remove', 3)
                D.save
            end
            has_montage(D)
            clear montname
            pp = D.montage('getnumber')
            for abc = 1:pp
                D = D.montage('switch',abc) %switch mont
                montname{abc} = D.montage('getname')
                if strfind(D.montage('getname'), 'Parcellated')
                    montparcell = abc;
                end
            end
            
            
            D = D.montage('switch',montparcell) %switch to source space mont
            D.save
            
        
    end
end

