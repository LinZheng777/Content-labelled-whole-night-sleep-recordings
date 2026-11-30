function [h, crit_p, adj_p, q] = fdr_bh(pvals, qlevel, method, report)
% Benjamini & Hochberg (1995) FDR control
% pvals: column vector
% qlevel: e.g., 0.05
% method: 'pdep' (BH) or 'dep' (BY)
% report: 'yes'/'no' (kept for compatibility)
    if nargin < 2 || isempty(qlevel), qlevel = 0.05; end
    if nargin < 3 || isempty(method), method = 'pdep'; end
    if nargin < 4 || isempty(report), report = 'no'; end %#ok<NASGU>

    p = pvals(:);
    m = length(p);

    [p_sorted, sort_ids] = sort(p);
    [~, unsort_ids] = sort(sort_ids);

    if strcmpi(method,'dep')
        % Benjamini–Yekutieli
        c_m = sum(1./(1:m));
    else
        % BH
        c_m = 1;
    end

    thresh = (1:m)'/m * (qlevel/c_m);
    w = find(p_sorted <= thresh, 1, 'last');

    h = false(m,1);
    crit_p = NaN;
    if ~isempty(w)
        h(1:w) = true;
        crit_p = p_sorted(w);
    end
    h = h(unsort_ids);

    % adjusted p-values (q-values, BH step-up)
    adj = p_sorted .* m ./ (1:m)';
    adj = min(1, cummin(flipud(adj)));
    adj = flipud(adj);
    adj_p = adj(unsort_ids);

    q = adj_p; % 常用把 BH-adjusted p 当 q-value
end