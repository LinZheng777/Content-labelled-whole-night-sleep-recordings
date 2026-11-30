function generate_example_data()
% GENERATE_EXAMPLE_DATA Recreate the supplied synthetic EEG and sleep staging.
% Contains no participant information and requires no real EEG input.
% All files are relative to this project's root, wherever the folder is moved.
root=fileparts(mfilename('fullpath')); addpath(root);
cfg=preprocessing_config(); addpath(cfg.eeglab_root); eeglab nogui;
out=fullfile(root,'example_data'); if ~isfolder(out), mkdir(out); end
assert(~isfile(fullfile(out,'sub-demo_eeg.mat')),...
    'Example EEG already exists; keep it or move it before regeneration.');
oldrng=rng; restore=onCleanup(@() rng(oldrng));
rng(20261026,'twister');
srate=250; epoch_seconds=30;
data2=[1 -1 -2 -2 -3 -3 0 0 -2 -3 -2 0 0 -3 -2 1];
n_epochs=numel(data2); n=epoch_seconds*srate*n_epochs;
t=(0:n-1)/srate; signal=zeros(64,n,'single');
% A shared component plus independent noise yields nonconstant channels.
for ch=1:64
    phase=2*pi*rand;
    signal(ch,:)=single(4*randn(1,n)+3*sin(2*pi*10*t+phase)+...
        1.5*sin(2*pi*22*t+phase/2)+12*sin(2*pi*0.03*t));
end
for e=1:n_epochs
    ix=(e-1)*epoch_seconds*srate+(1:epoch_seconds*srate);
    if ismember(data2(e),[-2 -3])
        amp=10+15*(data2(e)==-3);
        signal(:,ix)=signal(:,ix)+single(amp*(0.6+rand(64,1))*sin(2*pi*1*t(ix)));
        envelope=exp(-((t(ix)-t(ix(1))-15)/0.8).^2);
        signal(:,ix)=signal(:,ix)+single((2+rand(64,1))*...
            (envelope.*sin(2*pi*13*t(ix))));
    end
end
% Deliberate artifacts illustrate manual review; no detector performance claim.
e=4; ix=(e-1)*epoch_seconds*srate+(1:epoch_seconds*srate);
signal(5,ix)=signal(5,ix)+single(70*sin(2*pi*24*t(ix)));
e=12; ix=(e-1)*epoch_seconds*srate+(1:epoch_seconds*srate);
signal([1 2 5],ix)=signal([1 2 5],ix)+single(80*exp(...
    -((t(ix)-t(ix(1))-10)/0.7).^2));
EEG=eeg_emptyset(); EEG.data=signal; EEG.srate=srate;
EEG.nbchan=64; EEG.pnts=n; EEG.trials=1;
EEG.setname='SYNTHETIC DEMO - not participant data'; EEG.subject='sub-demo';
EEG.comments='Deterministic synthetic demonstration. No prior filtering.';
EEG.chanlocs=readlocs(cfg.channel_location_file);
for ch=1:64, EEG.chanlocs(ch).labels=cfg.channel_labels{ch}; end
EEG.etc.synthetic=true; EEG.etc.generator_seed=20261026;
EEG=eeg_checkset(EEG);
stage_result=zeros(size(data2));
for pair=[1 0;0 4;-1 1;-2 2;-3 3].'
    stage_result(data2==pair(1))=pair(2);
end
save(fullfile(out,'sub-demo_eeg.mat'),'EEG','-v7.3');
save(fullfile(out,'sub-demo_staging.mat'),'data2','stage_result','epoch_seconds');
example_info=struct('synthetic',true,'seed',20261026,'srate',srate,...
    'duration_seconds',n/srate,'n_channels',64,'n_epochs',n_epochs,...
    'n_nrem_epochs',sum(ismember(data2,[-2 -3])),'n_rem_epochs',sum(data2==0),...
    'injected_artifact_original_epochs',[4 12]);
save(fullfile(out,'example_info.mat'),'example_info');
fprintf('Synthetic EEG and staging saved in %s\n',out);
end
