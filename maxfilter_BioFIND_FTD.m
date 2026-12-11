% maxfilter_BIDS_FTLD(BASE_BIDS_DIR)
%Credit: Delshad Vaghari (BioFIND), Alistair Perry, Laura Hughes, AJ
% cf. https://github.com/delshadv/BioFIND-data-paper 

%% Setup
clear 
% Paths below for FIFFACCESS toolbox (http://kimmouutela.yolasite.com/meg-pd.php)
addpath /imaging/local/meg_misc/
addpath /neuro/meg_pd_1.2/
addpath /neuro/bin/util
addpath /imaging/local/software/neuromag/meg_pd_1.2/ % hpi points

%% Matlab pool stuff
 ParType = 0;  % Fun on Login machines (not generally advised!)
%ParType = 1;   % Run maxfilter call on Compute machines using spmd (faster)
%ParType = 2;   % Run on multiple Compute machines using parfor (best, but less feedback if crashes)

if ParType
NumWorkers = 11
P = cbupool(NumWorkers);
P.SubmitArguments = sprintf('--ntasks=%d --mem-per-cpu=8G --time=12:00:00 --constraint=maxfilter',NumWorkers);
parpool(P,NumWorkers)
end


% raw data dir in bids format
BASE_BIDS_DIR = '/imaging/rowe/FTLD_rsMEG/Release/' ;%

% Data paths

[participant_id, group] = textread(fullfile(BASE_BIDS_DIR,'participants.tsv'),'%s%s', 'headerlines', 1);

n_subjs = length(participant_id);

do_subjs = 1:n_subjs;


% Ensure outputs exits

OUTDIR = fullfile(BASE_BIDS_DIR,'derivatives','meg_derivatives');

% mkdir(OUTDIR)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Maxfilter
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%maxfstr = '!/neuro/bin/util/x86_64-pc-linux-gnu/maxfilter-2.2.14 '
maxfstr = ' /neuro/bin/util/maxfilter-2.2.14  '
tSSSstr = ' -st 10 -corr 0.98'; %these are defaults?
%tSSSstr = '';
dsstr = ''; %
incEEG = 0;
OverWrite = 1;
Nbuf = 600; % Number of buffers per session


%Basestr
basestr = ' -ctc /neuro/databases/ctc/ct_sparse_vectorview.fif -cal /neuro/databases/sss/sss_cal_vectorview.dat';
basestr = [basestr ' -linefreq 50 -hpisubt amp'];
basestr = [basestr ' -force'];

autobad_flag = 1;

% Set-up directories because doesn't always work in parfor loop
for subnum = do_subjs
    sub_dir{subnum} = fullfile(OUTDIR,participant_id{subnum});
    if exist(sub_dir{subnum})~=7; mkdir(sub_dir{subnum});end
   
    out_dir{subnum} = fullfile(sub_dir{subnum},'ses-meg1','meg');
    if exist(out_dir{subnum})~=7; mkdir(out_dir{subnum});end
       
    base_name{subnum} = sprintf('%s_ses-meg1_task-Rest',participant_id{subnum});
    raw_file{subnum} = fullfile(BASE_BIDS_DIR,participant_id{subnum},'ses-meg1','meg',[base_name{subnum} '_meg.fif'])
    
    if ~exist(raw_file{subnum},'file')
        error(raw_file{subnum},' does not exist')
    end
    
end


parfor subnum = do_subjs %parfor
    
    
 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Fit sphere (since better than MaxFilter does)
    
    headptsfile  = sprintf('%s%s_headpoints.txt',sub_dir{subnum},participant_id{subnum})  ;
    [co ki] = hpipoints(raw_file{subnum});
    headpoints = co(:,ki>1)'; % don't include the fiducial points
    headpoints = headpoints(~(headpoints(:,2)>0 & headpoints(:,3)<0),:);% Remove nose points
    
    
    % save('hpipoints.txt', '-ASCII', 'headpoints')
    fname = 'hpipoints.txt' ;
    parsave(sub_dir{subnum}, fname, headpoints) % calls the funtion below called 'parsave'
    
    cmd_fit = ['/imaging/local/software/neuromag/bin/util/fit_sphere_to_points hpipoints.txt'];
    [status spherefit] = unix(cmd_fit);
    if length(spherefit) < 1;
        error('Spherefit failed!')
    end
    fit = str2num(spherefit)*1000; % m to mm;
    origstr{subnum} = sprintf(' -origin %s %s %s -frame head',num2str(fit(1)),num2str(fit(2)),num2str(fit(3))) ;
    
 
end


parfor subnum = do_subjs %parfor
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1. Bad channel detection (this email says important if doing tSSS later https://www.jiscmail.ac.uk/cgi-bin/webadmin?A2=NEUROMEG;d3f363f3.1205)
    
    badfile = fullfile(out_dir{subnum},[base_name{subnum} '_proc-sss' '_bad.txt']); %sprintf('bad_autobad%d.txt',autobad_flag));
    
    if autobad_flag
        bad_outfile = fullfile(out_dir{subnum},'bad'); logfile = fullfile(out_dir{subnum},'bad.log');
        badstr  = sprintf(' -autobad %d -badlimit %d',1800,7); % 1800s is 30mins - ie enough for all do_sessions
        
        if ~exist(logfile,'file') | OverWrite
            filestr = sprintf(' -f %s -o %s.fif',raw_file{subnum},bad_outfile);
            posfile = fullfile(out_dir{subnum},[base_name{subnum} '_proc-sss' '_headpos.txt']);
            compstr = sprintf(' -headpos -hpistep 10 -hp %s',posfile);
            finstr = [maxfstr filestr origstr{subnum} basestr badstr compstr sprintf(' -v | tee %s.log',bad_outfile)]
            unix(finstr);
            delete(sprintf('%s.fif',bad_outfile));
        end
        
        % Pull out bad channels from logfile:
        delete(badfile); rik_eval(sprintf('!echo '' '' > %s', badfile));
        rik_eval(sprintf('!cat %s.log | sed -n -e ''/Detected/p'' -e ''/Static/p'' | cut -f 5- -d '' '' >> %s',bad_outfile,badfile));
        delete(logfile)
    else
        error('Manual bad channel files not available yet')
    end
    
    tmp=dlmread(badfile,' '); % Nbuf = size(tmp,1)-1; Doesn't work if subset of channels bad for short time
    tmp=reshape(tmp,1,prod(size(tmp)));
    tmp=tmp(tmp>0); % Omit zeros (padded by dlmread):
    
    % Mark bad based on threshold (currently ~5% of buffers (assuming 500 buffers)):
    [frq,allbad] = hist(tmp,unique(tmp));
    badchans = allbad(frq>0.05*Nbuf);
    if isempty(badchans) badstr = '';
    else
        badstr = sprintf(' -bad %s',num2str(badchans))
    end
    
    
    badstr_all{subnum} = badstr;
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 2. movecomp and tSSS and trans to first file. NB trans settings are turned off for
% this dataset
for subnum = do_subjs
    outfile = fullfile(out_dir{subnum},[base_name{subnum} '_proc-sss']); %sprintf('sss_autobad%d',autobad_flag));
    if ~exist(sprintf('%s.fif',outfile),'file') | ~exist([outfile '.log'],'file') | OverWrite
        transtr = '';  % sprintf(' -trans default ' ); not using as analyses will be in source space
        skipstr = '';
        compstr =  sprintf(' -movecomp inter'); %compstr = sprintf(' -movecomp');
        
        filestr = sprintf(' -f %s -o %s.fif',raw_file{subnum},outfile);
        finstr = [maxfstr filestr basestr badstr_all{subnum} tSSSstr skipstr compstr origstr{subnum} transtr dsstr sprintf(' -v | tee %s.log',outfile)]
        unix(finstr);
    end
end


% functions within parfor loops
function parsave(subdir, fname, headpoints)
%  save(fname, 'x', 'y')
cd(subdir)
cd('ses-meg1/meg')
save('hpipoints.txt', '-ASCII', 'headpoints')

end

function rik_eval(S)
eval(S);
end



