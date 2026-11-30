function outputs = run_demo_NREM()
% RUN_DEMO_NREM Filter the supplied example and open interactive N2/N3 QC.
% Run from MATLAB after opening this project root. Complete all eight GUI
% screens with Done. Each run writes a new folder under example_outputs.
root=fileparts(mfilename('fullpath')); addpath(root);
cfg=preprocessing_config();
tag=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
cfg.output_dir=fullfile(root,'example_outputs',['NREM_' tag]);
fprintf('Synthetic NREM example. Output: %s\n',cfg.output_dir);
outputs=preprocessing_NREM_github(cfg);
end
