clear; clc; close all;

%% Groups
group1_name = 'lc';
group1_path = '/Users/shelby/Desktop/Fiber_Photometry_Analysis_Scripts/Fear_Data/lc/';
group1_list = [1, 4, 6, 30, 31, 32, 35, 37, 38];

group2_name = 'il';
group2_path = '/Users/shelby/Desktop/Fiber_Photometry_Analysis_Scripts/Fear_Data/il/';
group2_list = [7, 8, 9, 10, 11, 12, 27, 28, 29];

Data_path = '/Users/shelby/Desktop/Fiber_Photometry_Analysis_Scripts/Fear_Data/';

%% Process groups
fprintf('\n########## GROUP 1: %s ##########\n', group1_name);
[Z1, time1, S1] = process_group(group1_path, group1_list, group1_name);
if ~isempty(S1)
    writetable(S1, sprintf('%sGroup_%s_Summary.xlsx', group1_path, group1_name));
end

fprintf('\n########## GROUP 2: %s ##########\n', group2_name);
[Z2, time2, S2] = process_group(group2_path, group2_list, group2_name);
if ~isempty(S2)
    writetable(S2, sprintf('%sGroup_%s_Summary.xlsx', group2_path, group2_name));
end

%% Plot
fig = figure('Units','inches', 'Position',[1 1 4 5], ...
             'PaperUnits','inches', 'PaperPosition',[0 0 4 5], ...
             'Color','w');
hold on

color_lc      = [244, 136, 146] / 255;
color_lc_fill = [250, 199, 204] / 255;
color_il      = [95, 191, 202] / 255;
color_il_fill = [159, 216, 223] / 255;

y_min_all = inf;
y_max_all = -inf;
h1 = []; h2 = [];

if ~isempty(Z1)
    m = mean(Z1, 1, 'omitnan');
    n = max(sum(~isnan(Z1(:,1))), 1);
    s = std(Z1, 0, 1, 'omitnan') ./ sqrt(n);
    fill([time1, fliplr(time1)], [m+s, fliplr(m-s)], ...
         color_lc_fill, 'EdgeColor','none', 'FaceAlpha',0.35)
    h1 = plot(time1, m, 'Color', color_lc, 'LineWidth', 0.8);
    y_min_all = min(y_min_all, min(m-s, [], 'omitnan'));
    y_max_all = max(y_max_all, max(m+s, [], 'omitnan'));
end

if ~isempty(Z2)
    m = mean(Z2, 1, 'omitnan');
    n = max(sum(~isnan(Z2(:,1))), 1);
    s = std(Z2, 0, 1, 'omitnan') ./ sqrt(n);
    fill([time2, fliplr(time2)], [m+s, fliplr(m-s)], ...
         color_il_fill, 'EdgeColor','none', 'FaceAlpha',0.35)
    h2 = plot(time2, m, 'Color', color_il, 'LineWidth', 0.8);
    y_min_all = min(y_min_all, min(m-s, [], 'omitnan'));
    y_max_all = max(y_max_all, max(m+s, [], 'omitnan'));
end

% Shock marker
plot([0 0], [-100 100], '--', 'Color',[0.55 0.55 0.55], 'LineWidth', 0.7);

xlim([-5, 10])
if isfinite(y_min_all) && isfinite(y_max_all)
    y_pad = 0.1 * (y_max_all - y_min_all);
    if y_pad == 0, y_pad = 0.5; end
    ylim([y_min_all - y_pad, y_max_all + y_pad])
else
    ylim([-1.5, 4.5])
end

xlabel('Time relative to shock (s)', 'FontSize',14, 'FontWeight','bold', 'FontName','Arial')
ylabel('Z-score average', 'FontSize',14, 'FontWeight','bold', 'FontName','Arial')

set(gca, 'FontSize',13, 'FontName','Arial', 'FontWeight','bold', ...
    'LineWidth',1.2, 'TickDir','in', 'TickLength',[0.015 0.015], ...
    'Box','off', 'XColor','k', 'YColor','k', 'Color','w')

if ~isempty(h1) && ~isempty(h2)
    lg = legend([h1, h2], {'LC complex-PVT', 'IL-PVT'}, 'Location','northwest');
elseif ~isempty(h1)
    lg = legend(h1, {'LC complex-PVT'}, 'Location','northwest');
elseif ~isempty(h2)
    lg = legend(h2, {'IL-PVT'}, 'Location','northwest');
end
if exist('lg','var')
    set(lg, 'Box','off', 'FontSize',13, 'FontName','Arial', ...
        'FontWeight','bold', 'Color','none')
end

%% Export
out_dir  = Data_path;
out_name = 'GroupCompare_ShockAverageTrace';

exportgraphics(fig, fullfile(out_dir,[out_name '.pdf']), 'ContentType','vector', 'BackgroundColor','white');
exportgraphics(fig, fullfile(out_dir,[out_name '.eps']), 'ContentType','vector', 'BackgroundColor','white');
print(fig, fullfile(out_dir,[out_name '.svg']), '-dsvg', '-painters');
exportgraphics(fig, fullfile(out_dir,[out_name '.png']), 'Resolution',600, 'BackgroundColor','white');

fprintf('Saved: %s.{pdf,eps,svg,png}\n', fullfile(out_dir, out_name));
disp('All done.')

%% ===== Local functions =====
function [Z_all, time_ref, AllSummary] = process_group(file_path, animal_list, group_name)
    n_animal = length(animal_list);
    AllSummary_cell = cell(n_animal,1);
    Z_all = []; time_ref = [];

    for k = 1:n_animal
        animal_number = animal_list(k);
        fprintf('\n--- %s: animal %d (%d/%d) ---\n', group_name, animal_number, k, n_animal);
        try
            [z_avg, t_trial, Summary] = analyze_one_animal(file_path, animal_number);
            AllSummary_cell{k} = Summary;
            if isempty(Z_all)
                Z_all = z_avg(:)'; time_ref = t_trial(:)';
            elseif length(z_avg) == length(time_ref)
                Z_all(end+1, :) = z_avg(:)';
            else
                warning('Animal %d: trial length mismatch, skipped.', animal_number);
            end
        catch ME
            fprintf('!!! Animal %d failed: %s\n', animal_number, ME.message);
            AllSummary_cell{k} = [];
        end
    end

    valid_idx = ~cellfun(@isempty, AllSummary_cell);
    if any(valid_idx)
        AllSummary = vertcat(AllSummary_cell{valid_idx});
    else
        AllSummary = [];
    end
end

function [z_avg, t_trial, Summary] = analyze_one_animal(file_path, animal_number)
    filename = sprintf('%s%d.csv', file_path, animal_number);
    if ~isfile(filename), error('File not found: %s', filename); end

    data = readmatrix(filename);
    F410_all = data(:,2);
    F470_all = data(:,3);
    marker   = data(:,5);
    Fs = 20;

    marker_binary = double(marker(:) ~= 0);
    edges = diff([0; marker_binary; 0]);
    marker_starts = find(edges == 1);
    marker_ends   = find(edges == -1) - 1;

    fprintf('  Number of markers: %d\n', length(marker_starts));
    if length(marker_starts) < 5
        error('Expected 5 markers, found %d', length(marker_starts));
    end

    rec_start = marker_starts(1);
    rec_end   = marker_ends(5);
    fprintf('  Recording range: frame %d ~ %d (%.1f s)\n', ...
        rec_start, rec_end, (rec_end - rec_start + 1)/Fs);

    F470 = F470_all(rec_start:rec_end);
    F410 = F410_all(rec_start:rec_end);
    shock_idx = marker_starts(2:4) - rec_start + 1;
    fprintf('  Shock frames (relative): %d, %d, %d\n', shock_idx(1), shock_idx(2), shock_idx(3));

    F470 = remove_outlier(F470);
    F410 = remove_outlier(F410);

    F470_smooth = movmedian(F470, Fs*1);
    F410_smooth = movmedian(F410, Fs*1);

    F0_470 = movmedian(F470_smooth, Fs*20);
    F0_410 = movmedian(F410_smooth, Fs*20);

    dFF470 = (F470_smooth - F0_470) ./ F0_470;
    dFF410 = (F410_smooth - F0_410) ./ F0_410;

    X = [ones(length(dFF410),1), dFF410];
    beta = X \ dFF470;
    signal = dFF470 - X * beta;

    pre_time = 5; post_time = 10;
    t_trial = (-pre_time : 1/Fs : post_time)';
    n_trial = length(t_trial);

    z_trials = nan(3, n_trial);
    pre_mask = t_trial >= -pre_time & t_trial < 0;

    for k = 1:3
        idx_start = shock_idx(k) - pre_time*Fs;
        idx_end   = idx_start + n_trial - 1;
        if idx_start < 1 || idx_end > length(signal)
            warning('Trial %d out of range, skipped.', k); continue;
        end
        seg = signal(idx_start:idx_end);
        pre_seg = seg(pre_mask);
        mu = mean(pre_seg); sd = std(pre_seg);
        if sd == 0 || isnan(sd), sd = eps; end
        z_trials(k, :) = (seg - mu) / sd;
    end

    z_avg = mean(z_trials, 1, 'omitnan');

    post_mask = t_trial >= 0 & t_trial <= post_time;
    t_post = t_trial(post_mask);
    z_post = z_avg(post_mask);

    [peak_z, peak_idx] = max(z_post);
    time_to_peak = t_post(peak_idx);
    AUC_pos = trapz(t_post, max(z_post, 0));
    AUC_net = trapz(t_post, z_post);

    fprintf(['  Peak_z = %.3f | Time_to_Peak = %.2f s | ' ...
             'AUC_pos = %.3f | AUC_net = %.3f\n'], ...
        peak_z, time_to_peak, AUC_pos, AUC_net);

    Summary = table(animal_number, peak_z, time_to_peak, AUC_pos, AUC_net, ...
        'VariableNames', {'Animal_ID','Peak_zscore','Time_to_Peak_s','AUC_pos','AUC_net'});
end

function y = remove_outlier(x)
    x = x(:);
    med_value = median(x);
    mad_value = mad(x,1);
    bad = (x > med_value + 5*mad_value) | (x < med_value - 5*mad_value);
    y = x;
    good = find(~bad);
    if any(bad)
        y(bad) = interp1(good, x(good), find(bad), 'linear', 'extrap');
    end
end