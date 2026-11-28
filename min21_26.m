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
[Z1, time1] = process_group(group1_path, group1_list, group1_name);

fprintf('\n########## GROUP 2: %s ##########\n', group2_name);
[Z2, time2] = process_group(group2_path, group2_list, group2_name);

%% Plot (21–26 min window)
fig = figure('Units','inches', 'Position',[1 1 12 3.5], 'Color','w');
ax  = axes('Parent', fig); hold(ax, 'on')

color_lc      = [244, 136, 146] / 255;
color_lc_fill = [250, 199, 204] / 255;
color_il      = [95, 191, 202]  / 255;
color_il_fill = [159, 216, 223] / 255;

t_window = [21, 26];

h1 = []; h2 = [];
if ~isempty(Z1)
    [h1] = plot_group(ax, Z1, time1, t_window, color_lc, color_lc_fill);
end
if ~isempty(Z2)
    [h2] = plot_group(ax, Z2, time2, t_window, color_il, color_il_fill);
end

xlim(ax, t_window)
ylim(ax, [-2, 2.5])

xlabel(ax, 'Time (min)',     'FontSize',14, 'FontWeight','bold', 'FontName','Arial')
ylabel(ax, 'Z-score average','FontSize',14, 'FontWeight','bold', 'FontName','Arial')

set(ax, 'FontSize',13, 'FontName','Arial', 'FontWeight','bold', ...
    'LineWidth',1.2, 'TickDir','in', 'TickLength',[0.015 0.015], ...
    'Box','off', 'XColor','k', 'YColor','k', 'Color','w', 'Layer','top', ...
    'Position',[0.09 0.20 0.88 0.75])

lg = [];
if ~isempty(h1) && ~isempty(h2)
    lg = legend(ax, [h1, h2], {'LC complex-PVT','IL-PVT'}, 'Location','northeast');
elseif ~isempty(h1)
    lg = legend(ax, h1, {'LC complex-PVT'}, 'Location','northeast');
elseif ~isempty(h2)
    lg = legend(ax, h2, {'IL-PVT'}, 'Location','northeast');
end
if ~isempty(lg)
    set(lg, 'Box','off', 'FontSize',13, 'FontName','Arial', ...
        'FontWeight','bold', 'Color','none')
end
drawnow

%% Export
out_dir  = Data_path;
out_name = 'GroupCompare_AverageTrace_21to26min';
pdf_path = fullfile(out_dir, [out_name '.pdf']);
png_path = fullfile(out_dir, [out_name '.png']);

exportgraphics(fig, pdf_path, 'ContentType','vector', 'BackgroundColor','white');
exportgraphics(fig, png_path, 'Resolution',600, 'BackgroundColor','white');

fprintf('Saved: %s , %s\n', pdf_path, png_path);
disp('All done.')

%% ===== Local functions =====
function h = plot_group(ax, Z, time, t_window, color_line, color_fill)
    band_alpha   = 0.5;
    band_max_pts = 2000;

    m = mean(Z, 1, 'omitnan');
    s = std(Z, 0, 1, 'omitnan') ./ sqrt(size(Z,1));
    t = time / 60;

    up = m + s; lo = m - s;
    if any(~isfinite(up)) || any(~isfinite(lo))
        up = fillmissing(up, 'linear', 'EndValues','nearest');
        lo = fillmissing(lo, 'linear', 'EndValues','nearest');
    end

    mask = t >= t_window(1) & t <= t_window(2);
    tp = t(mask); mp = m(mask);
    up = up(mask); lo = lo(mask);

    ds = max(1, ceil(numel(tp) / band_max_pts));
    tf = tp(1:ds:end); uf = up(1:ds:end); lf = lo(1:ds:end);

    fill(ax, [tf, fliplr(tf)], [uf, fliplr(lf)], color_fill, ...
        'FaceAlpha', band_alpha, 'EdgeColor','none', 'Clipping','off');

    h = plot(ax, tp, mp, 'Color', color_line, 'LineWidth', 1.2);
end

function [Z_all, time_ref] = process_group(file_path, animal_list, group_name)
    n_animal = length(animal_list);
    Z_all = []; time_ref = [];

    for k = 1:n_animal
        animal_number = animal_list(k);
        fprintf('\n--- %s: animal %d (%d/%d) ---\n', group_name, animal_number, k, n_animal);
        try
            [sig_z, t] = analyze_one_animal(file_path, animal_number);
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
        end
    end
end

function [signal_z, time] = analyze_one_animal(file_path, animal_number)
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