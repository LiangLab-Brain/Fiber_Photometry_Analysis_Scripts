clear; clc; close all;

%% Groups
group1_name = 'lc';
group1_path = '/Users/shelby/Desktop/Fiber_Photometry_Analysis_Scripts/Extinction_Data/lc/';
group1_list = [1, 4, 6, 30, 31, 32, 35, 37, 38];

group2_name = 'il';
group2_path = '/Users/shelby/Desktop/Fiber_Photometry_Analysis_Scripts/Extinction_Data/il/';
group2_list = [7, 8, 9, 10, 11, 12, 27, 28, 29];

Data_path = '/Users/shelby/Desktop/Fiber_Photometry_Analysis_Scripts/Extinction_Data/';

%% Process groups
fprintf('\n########## GROUP 1: %s ##########\n', group1_name);
[Z1, time1, T1, S1] = process_group(group1_path, group1_list, group1_name);
if ~isempty(T1)
    writetable(T1, sprintf('%sGroup_%s_Transient.xlsx', group1_path, group1_name));
    writetable(S1, sprintf('%sGroup_%s_Summary.xlsx',   group1_path, group1_name));
end

fprintf('\n########## GROUP 2: %s ##########\n', group2_name);
[Z2, time2, T2, S2] = process_group(group2_path, group2_list, group2_name);
if ~isempty(T2)
    writetable(T2, sprintf('%sGroup_%s_Transient.xlsx', group2_path, group2_name));
    writetable(S2, sprintf('%sGroup_%s_Summary.xlsx',   group2_path, group2_name));
end

%% Plot
fig = figure('Units','inches', 'Position',[1 1 7 3.5], ...
             'PaperUnits','inches', 'PaperPosition',[0 0 7 3.5], ...
             'Color','w');
hold on

color_lc      = [244, 136, 146] / 255;
color_lc_fill = [250, 199, 204] / 255;
color_il      = [95, 191, 202] / 255;
color_il_fill = [159, 216, 223] / 255;

y_min_all = inf; y_max_all = -inf;
h1 = []; h2 = [];

if ~isempty(Z1)
    m = mean(Z1, 1, 'omitnan');
    s = std(Z1, 0, 1, 'omitnan') ./ sqrt(size(Z1,1));
    t = time1 / 60;
    fill([t, fliplr(t)], [m+s, fliplr(m-s)], color_lc_fill, ...
         'EdgeColor', color_lc, 'LineWidth', 0.3, 'FaceAlpha', 0.35)
    h1 = plot(t, m, 'Color', color_lc, 'LineWidth', 0.8);
    y_min_all = min(y_min_all, min(m-s, [], 'omitnan'));
    y_max_all = max(y_max_all, max(m+s, [], 'omitnan'));
end

if ~isempty(Z2)
    m = mean(Z2, 1, 'omitnan');
    s = std(Z2, 0, 1, 'omitnan') ./ sqrt(size(Z2,1));
    t = time2 / 60;
    fill([t, fliplr(t)], [m+s, fliplr(m-s)], color_il_fill, ...
         'EdgeColor', color_il, 'LineWidth', 0.3, 'FaceAlpha', 0.35)
    h2 = plot(t, m, 'Color', color_il, 'LineWidth', 0.8);
    y_min_all = min(y_min_all, min(m-s, [], 'omitnan'));
    y_max_all = max(y_max_all, max(m+s, [], 'omitnan'));
end

xlim([0, 45])
if isfinite(y_min_all) && isfinite(y_max_all)
    y_pad = 0.1 * (y_max_all - y_min_all);
    if y_pad == 0, y_pad = 0.5; end
    ylim([y_min_all - y_pad, y_max_all + y_pad])
else
    ylim([-1.5, 4.5])
end

xlabel('Time (min)', 'FontSize',14, 'FontWeight','bold', 'FontName','Arial')
ylabel('Z-score average', 'FontSize',14, 'FontWeight','bold', 'FontName','Arial')

set(gca, 'FontSize',13, 'FontName','Arial', 'FontWeight','bold', ...
    'LineWidth',1.2, 'TickDir','in', 'TickLength',[0.015 0.015], ...
    'Box','off', 'XColor','k', 'YColor','k', 'Color','w')

if ~isempty(h1) && ~isempty(h2)
    lg = legend([h1, h2], {'LC complex-PVT','IL-PVT'}, 'Location','northeast');
elseif ~isempty(h1)
    lg = legend(h1, {'LC complex-PVT'}, 'Location','northeast');
elseif ~isempty(h2)
    lg = legend(h2, {'IL-PVT'}, 'Location','northeast');
end
if exist('lg','var')
    set(lg, 'Box','off', 'FontSize',13, 'FontName','Arial', ...
        'FontWeight','bold', 'Color','none')
end

%% Export
out_dir  = Data_path;
out_name = 'GroupCompare_AverageTrace';

exportgraphics(fig, fullfile(out_dir,[out_name '.pdf']), 'ContentType','vector', 'BackgroundColor','white');
exportgraphics(fig, fullfile(out_dir,[out_name '.eps']), 'ContentType','vector', 'BackgroundColor','white');
print(fig, fullfile(out_dir,[out_name '.svg']), '-dsvg', '-painters');
exportgraphics(fig, fullfile(out_dir,[out_name '.png']), 'Resolution',600, 'BackgroundColor','white');

fprintf('Saved: %s.{pdf,eps,svg,png}\n', fullfile(out_dir, out_name));
disp('All done.')

%% ===== Local functions =====
function [Z_all, time_ref, AllTransient, AllSummary] = process_group(file_path, animal_list, group_name)
    n_animal = length(animal_list);
    Transient_cell = cell(n_animal,1);
    Summary_cell   = cell(n_animal,1);
    Z_all = []; time_ref = [];

    for k = 1:n_animal
        animal_number = animal_list(k);
        fprintf('\n--- %s: animal %d (%d/%d) ---\n', group_name, animal_number, k, n_animal);
        try
            [T_tr, T_sm, sig_z, t] = analyze_one_animal(file_path, animal_number);
            Transient_cell{k} = T_tr;
            Summary_cell{k}   = T_sm;
            if isempty(Z_all)
                Z_all = sig_z(:)'; time_ref = t(:)';
            else
                n_min = min(size(Z_all,2), length(sig_z));
                Z_all    = Z_all(:, 1:n_min);
                time_ref = time_ref(1:n_min);
                Z_all(end+1, :) = sig_z(1:n_min)'; %#ok<SAGROW>
            end
        catch ME
            fprintf('!!! Animal %d failed: %s\n', animal_number, ME.message);
            Transient_cell{k} = []; Summary_cell{k} = [];
        end
    end

    AllTransient = vertcat(Transient_cell{~cellfun(@isempty, Transient_cell)});
    AllSummary   = vertcat(Summary_cell{~cellfun(@isempty, Summary_cell)});
    if isempty(AllTransient), AllTransient = []; end
    if isempty(AllSummary),   AllSummary   = []; end
end

function [Transient_table, Summary, signal_z, time] = analyze_one_animal(file_path, animal_number)
    filename = sprintf('%s%d.csv', file_path, animal_number);
    if ~isfile(filename), error('File not found: %s', filename); end

    data = readmatrix(filename);
    F410_all = data(:,2);
    F470_all = data(:,3);
    marker   = data(:,5);

    Fs = 20;
    recording_time = 2700;

    start_index = find(marker==1, 1, 'first');
    if isempty(start_index), error('No start marker'); end
    end_index = start_index + recording_time*Fs - 1;
    if end_index > length(F470_all), error('Recording too short'); end

    F470 = F470_all(start_index:end_index);
    F410 = F410_all(start_index:end_index);
    time = (0:length(F470)-1)' / Fs;
    fprintf('Frames: %d\n', length(F470));

    F470 = remove_outlier(F470);
    F410 = remove_outlier(F410);

    F470_smooth = movmedian(F470, Fs*5);
    F410_smooth = movmedian(F410, Fs*5);
    F0_470 = movmedian(F470_smooth, Fs*60);
    F0_410 = movmedian(F410_smooth, Fs*60);

    dFF470 = (F470_smooth - F0_470) ./ F0_470;
    dFF410 = (F410_smooth - F0_410) ./ F0_410;

    X = [ones(length(dFF410),1), dFF410];
    beta = X \ dFF470;
    signal = dFF470 - X * beta;
    signal_z = (signal - mean(signal)) ./ std(signal);

    Periods = {'Early', 0, 600; 'Late', 600, 2700};
    n_seg = size(Periods,1);
    Transient_cell = cell(n_seg,1);
    Summary_cell   = cell(n_seg,1);

    for p = 1:n_seg
        period_name = Periods{p,1};
        t_start = Periods{p,2}; t_end = Periods{p,3};
        idx = time >= t_start & time < t_end;

        seg_signal   = signal(idx);
        seg_signal_z = signal_z(idx);
        seg_duration = t_end - t_start;

        std_signal = std(seg_signal_z);
        [pks, locs, widths] = findpeaks(seg_signal_z, ...
            'MinPeakHeight',     1.0*std_signal, ...
            'MinPeakProminence', 1.0*std_signal, ...
            'MinPeakDistance',   Fs*2, ...
            'MinPeakWidth',      3, ...
            'MaxPeakWidth',      300, ...
            'WidthReference',    'halfheight');

        n_ev = length(pks);
        fprintf('  %s: %d events\n', period_name, n_ev);

        FWHM     = widths / Fs;
        AUC_z    = zeros(n_ev,1);
        AUC_dFF  = zeros(n_ev,1);
        Peak_dFF = zeros(n_ev,1);

        for i = 1:n_ev
            center = locs(i);
            hh = pks(i)/2;

            left = find(seg_signal_z(1:center) < hh, 1, 'last');
            if isempty(left), left = 1; end

            tmp = find(seg_signal_z(center:end) < hh, 1, 'first');
            if isempty(tmp), right = length(seg_signal_z);
            else, right = center + tmp - 1; end

            seg_z = seg_signal_z(left:right); seg_z(seg_z<0) = 0;
            AUC_z(i) = simpson_integral(seg_z, 1/Fs);

            seg_d = seg_signal(left:right); seg_d(seg_d<0) = 0;
            AUC_dFF(i) = simpson_integral(seg_d, 1/Fs);

            Peak_dFF(i) = seg_signal(center);
        end

        Event_frequency = n_ev / seg_duration;

        T = table( ...
            repmat(animal_number, n_ev, 1), ...
            repmat({period_name}, n_ev, 1), ...
            (1:n_ev)', pks, Peak_dFF, AUC_z, AUC_dFF, FWHM, ...
            'VariableNames', ...
            {'Animal_ID','Period','Transient_ID','Peak_zscore', ...
             'Peak_dFF','AUC_z','AUC_dFF','FWHM_s'});
        Transient_cell{p} = T;

        S = table( ...
            animal_number, {period_name}, seg_duration, ...
            n_ev, Event_frequency, ...
            mean(pks,'omitnan'), mean(Peak_dFF,'omitnan'), ...
            mean(AUC_z,'omitnan'), mean(AUC_dFF,'omitnan'), ...
            mean(FWHM,'omitnan'), ...
            sum(AUC_z,'omitnan'), sum(AUC_dFF,'omitnan'), ...
            'VariableNames', ...
            {'Animal_ID','Period','Recording_Time_s','Event_Number', ...
             'Event_Frequency_Hz','Mean_Peak_zscore','Mean_Peak_dFF', ...
             'Mean_AUC_z','Mean_AUC_dFF','Mean_FWHM_s', ...
             'Total_AUC_z','Total_AUC_dFF'});
        Summary_cell{p} = S;
    end

    Transient_table = vertcat(Transient_cell{:});
    Summary         = vertcat(Summary_cell{:});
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

function area = simpson_integral(y, dx)
    y = y(:);
    n = length(y);
    if mod(n,2) == 0, y = y(1:end-1); end
    if length(y) < 3
        area = trapz(y)*dx; return
    end
    area = dx/3 * (y(1) + y(end) + ...
        4*sum(y(2:2:end-1)) + 2*sum(y(3:2:end-2)));
end