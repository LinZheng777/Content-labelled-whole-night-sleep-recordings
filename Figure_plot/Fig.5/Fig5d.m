% Exploratory correlations between sleep ratings and whole-night EEG measures.
% Stars indicate unadjusted two-sided Spearman p values.
clear; clc;

%% 1. Define paths

script_path = mfilename('fullpath');
script_dir = fileparts(script_path);

obj_file = fullfile(script_dir, 'Fig5d_obj.csv');
suj_file = fullfile(script_dir, 'Fig5d_suj.csv');

output_dir = script_dir;

fprintf('Objective data file: %s\n', obj_file);
fprintf('Subjective data file: %s\n', suj_file);
fprintf('Output directory: %s\n', output_dir);

%% 2. Load data

data_obj = readtable(obj_file);
data_suj = readtable(suj_file);

if ~ismember('subjects', data_obj.Properties.VariableNames)
    error('Fig5d_obj.csv must contain a column named "subjects".');
end

if ~ismember('subjects', data_suj.Properties.VariableNames)
    error('Fig5d_suj.csv must contain a column named "subjects".');
end

%% 3. Match subjects and keep the same order

common_subjects = intersect(data_obj.subjects, data_suj.subjects, 'stable');

[~, idx_obj] = ismember(common_subjects, data_obj.subjects);
[~, idx_suj] = ismember(common_subjects, data_suj.subjects);

data_obj_matched = data_obj(idx_obj, :);
data_suj_matched = data_suj(idx_suj, :);

fprintf('Matched participants: %d\n', numel(common_subjects));

%% 4. Remove subject column and convert to matrices

data_obj_values = removevars(data_obj_matched, 'subjects');
data_suj_values = removevars(data_suj_matched, 'subjects');

labels_x = data_obj_values.Properties.VariableNames;  % objective variables
labels_y = data_suj_values.Properties.VariableNames;  % subjective variables

matrix_obj = table2array(data_obj_values);
matrix_suj = table2array(data_suj_values);

if ~isnumeric(matrix_obj) || ~isnumeric(matrix_suj)
    error('All columns except "subjects" must be numeric.');
end

%% 5. Compute Spearman correlations

n_suj = size(matrix_suj, 2);
n_obj = size(matrix_obj, 2);

result_r = nan(n_suj, n_obj);
result_p = nan(n_suj, n_obj);

for i = 1:n_suj
    for j = 1:n_obj
        [r, p] = corr( ...
            matrix_suj(:, i), ...
            matrix_obj(:, j), ...
            'Type', 'Spearman', 'Tail', 'both', ...
            'Rows', 'complete' ...
        );

        result_r(i, j) = r;
        result_p(i, j) = p;
    end
end

fprintf('Spearman correlations completed.\n');

%% 6. Save result matrices

r_table = array2table(result_r, ...
    'VariableNames', labels_x, ...
    'RowNames', labels_y);

p_table = array2table(result_p, ...
    'VariableNames', labels_x, ...
    'RowNames', labels_y);


writetable(r_table, fullfile(output_dir, 'Fig5d_spearman_r.csv'), ...
    'WriteRowNames', true);

writetable(p_table, fullfile(output_dir, 'Fig5d_spearman_p_uncorrected.csv'), ...
    'WriteRowNames', true);


fprintf('Saved correlation matrices:\n');
fprintf('  Fig5d_spearman_r.csv\n');
fprintf('  Fig5d_spearman_p_uncorrected.csv\n');

%% 7. Plot heatmap if SHeatmap11 is available

if exist('SHeatmap11', 'file') == 2
    SHM = SHeatmap11(result_r, result_p, 'Format', 'acirc');
    SHM = SHM.draw();

    SHM.ax.XTickLabel = labels_x;
    SHM.ax.YTickLabel = labels_y;

    SHM.setText();
    SHM.setp();

    title(SHM.ax, 'Spearman correlation, uncorrected');

    print(gcf, fullfile(script_dir, 'Fig5d.svg'), '-dsvg', '-painters');
    fprintf('Heatmap plotted using uncorrected p values.\n');
else
    warning(['SHeatmap11.m was not found on the MATLAB path. ', ...
             'The CSV result matrices were saved, but the heatmap was not plotted.']);
end
