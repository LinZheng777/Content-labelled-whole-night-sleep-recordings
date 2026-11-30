function [filtered, analytic, ranges] = filter_qc_runs(data, cfg, filename, stages, rate)
% Filter and Hilbert-transform each uninterrupted retained run.
meta = pop_loadset('filename',filename,'loadmode','info');
qc = meta.etc.nrem_qc;
assert(isequal(stages(:), qc.kept_stage_negative(:)), 'Use matched extracted staging.');
assert(rate == data.fsample && meta.pnts == numel(stages)*30*rate);
ranges = qc.output_sample_ranges;
filtered = data;
analytic = complex(zeros(size(data.trial{1})));
for j = 1:size(ranges,1)
    span = ranges(j,1):ranges(j,2);
    block = ft_redefinetrial(struct('begsample',span(1),'endsample',span(end)),data);
    block = ft_preprocessing(cfg,block);
    filtered.trial{1}(:,span) = block.trial{1};
    analytic(:,span) = hilbert(block.trial{1}.').';
end
end
