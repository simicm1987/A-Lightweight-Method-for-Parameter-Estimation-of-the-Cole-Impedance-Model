% ============================================================
% apple_nyquist_Fig3.m
%
% Fig. 3: measured and fitted Nyquist plots of the edible and rotten
% apple regions (proposed method and reference CNLS), with photographs.
% Run apple_estimates_TableII.m first.
% Requires data/edible_apple.png and data/rotten_apple.png.
% Writes results/Fig3_apple_nyquist.png (600 dpi).
%
% Manuscript: Section III-B, Fig. 3
% ============================================================
clear;
close all;
clc;
here = fileparts(mfilename('fullpath'));

% ============================================================
% FINAL APPLE NYQUIST FIGURE FOR IEEE MANUSCRIPT
% ============================================================

% ------------------------------------------------------------
% FILES
% ------------------------------------------------------------

file_edible = fullfile(here, 'results', 'apple_edible.mat');
file_rotten = fullfile(here, 'results', 'apple_rotten.mat');

image_edible = fullfile(here, 'data', 'edible_apple.png');
image_rotten = fullfile(here, 'data', 'rotten_apple.png');


% ------------------------------------------------------------
% LOAD RESULTS
% ------------------------------------------------------------

E = load(file_edible);
R = load(file_rotten);

img_edible = imread(image_edible);
img_rotten = imread(image_rotten);


% ============================================================
% FIGURE SETTINGS
% ============================================================

% Approximately IEEE single-column width
fig_width_cm  = 8.6;
fig_height_cm = 6.6;

% Serif font consistent with the other manuscript figures
plot_font = 'Times';

font_axis   = 10;
font_label  = 11;
font_legend = 9;
font_text   = 9;

line_width_method = 1.4;
line_width_cnls  = 1.2;

measured_marker_size = 7;


% ============================================================
% CREATE FIGURE
% ============================================================

fig = figure(1);
clf;

set(fig, ...
    'units', 'centimeters', ...
    'position', [2 2 fig_width_cm fig_height_cm], ...
    'paperunits', 'centimeters', ...
    'papersize', [fig_width_cm fig_height_cm], ...
    'paperposition', [0 0 fig_width_cm fig_height_cm], ...
    'color', 'w');

hold on;


% ============================================================
% MEASURED DATA
% ============================================================

% Edible region
h_meas = plot(E.RR, E.XX, '.', ...
              'color', [1 0 0], ...
              'markersize', measured_marker_size);

% Rotten region
plot(R.RR, R.XX, '.', ...
     'color', [1 0 0], ...
     'markersize', measured_marker_size);


% ============================================================
% PROPOSED METHOD
% ============================================================

% Edible region
h_method = plot(E.R_est, E.X_est, '--', ...
                'color', [0 0 1], ...
                'linewidth', line_width_method);

% Rotten region
plot(R.R_est, R.X_est, '--', ...
     'color', [0 0 1], ...
     'linewidth', line_width_method);


% ============================================================
% REFERENCE CNLS
% ============================================================

% Edible region
h_cnls = plot(E.R_cnls, E.X_cnls, '-', ...
               'color', [0 0 0], ...
               'linewidth', line_width_cnls);

% Rotten region
plot(R.R_cnls, R.X_cnls, '-', ...
     'color', [0 0 0], ...
     'linewidth', line_width_cnls);


% ============================================================
% AXES
% ============================================================

xlabel('Real part of impedance (\Omega)', ...
       'fontsize', font_label, ...
       'fontname', plot_font);

ylabel('-Imaginary part of impedance (\Omega)', ...
       'fontsize', font_label, ...
       'fontname', plot_font);

ax = gca;

set(ax, ...
    'fontname', plot_font, ...
    'fontsize', font_axis, ...
    'linewidth', 0.9, ...
    'box', 'on', ...
    'tickdir', 'in', ...
    'ticklength', [0.025 0.025]);

xlim([0 1050]);
ylim([0 260]);

grid off;


% ============================================================
% LEGEND
% ============================================================

leg = legend([h_meas h_method h_cnls], ...
             {'Measured', 'Our method', 'CNLS'}, ...
             'location', 'northwest');

set(leg, ...
    'fontsize', font_legend, ...
    'fontname', plot_font, ...
    'box', 'off');


% ============================================================
% ADD APPLE PHOTOGRAPHS
% ============================================================

% ------------------------------------------------------------
% EDIBLE APPLE IMAGE
% ------------------------------------------------------------

edible_x1 = 260;
edible_x2 = 420;

edible_y1 = 10;
edible_y2 = 75;

h_img1 = image([edible_x1 edible_x2], ...
               [edible_y1 edible_y2], ...
               flipud(img_edible));

set(h_img1, 'handlevisibility', 'off');


% ------------------------------------------------------------
% ROTTEN APPLE IMAGE
% ------------------------------------------------------------

rotten_x1 = 590;
rotten_x2 = 790;

rotten_y1 = 85;
rotten_y2 = 175;

h_img2 = image([rotten_x1 rotten_x2], ...
               [rotten_y1 rotten_y2], ...
               flipud(img_rotten));

set(h_img2, 'handlevisibility', 'off');


% image() may reverse the y-axis in some Octave versions
set(gca, 'ydir', 'normal');


% ============================================================
% PHOTO LABELS
% ============================================================

% Move "Edible part" to the clear space right of the small photo
text(430, 25, ...
     'Edible part', ...
     'fontsize', font_text, ...
     'fontname', plot_font, ...
     'horizontalalignment', 'left', ...
     'verticalalignment', 'middle');


% Keep "Rotten part" in the clear space right of the large photo
text(800, 88, ...
     'Rotten part', ...
     'fontsize', font_text, ...
     'fontname', plot_font, ...
     'horizontalalignment', 'left', ...
     'verticalalignment', 'middle');


% ============================================================
% FREQUENCY INDICES
% ============================================================

[~, idx_E_low]  = min(E.ff);
[~, idx_E_high] = max(E.ff);

[~, idx_R_low]  = min(R.ff);
[~, idx_R_high] = max(R.ff);


% ============================================================
% FREQUENCY LABELS - EDIBLE REGION
% ============================================================

% High-frequency end
% Move left/down so that the label does not overlap the curve
text(80, 58, ...
     sprintf('%.0f kHz', E.ff(idx_E_high)/1e3), ...
     'fontsize', font_text, ...
     'fontname', plot_font, ...
     'horizontalalignment', 'left', ...
     'verticalalignment', 'middle');


% Low-frequency end
% Move slightly right of the arc
text(415, 93, ...
     sprintf('%.0f kHz', E.ff(idx_E_low)/1e3), ...
     'fontsize', font_text, ...
     'fontname', plot_font, ...
     'horizontalalignment', 'left', ...
     'verticalalignment', 'middle');


% ============================================================
% FREQUENCY LABELS - ROTTEN REGION
% ============================================================

% High-frequency end
% Put label in the empty region below-left of the rising branch
text(350, 126, ...
     sprintf('%.0f kHz', R.ff(idx_R_high)/1e3), ...
     'fontsize', font_text, ...
     'fontname', plot_font, ...
     'horizontalalignment', 'left', ...
     'verticalalignment', 'middle');


% Low-frequency end
% Place outside the descending branch
text(850, 140, ...
     sprintf('%.0f kHz', R.ff(idx_R_low)/1e3), ...
     'fontsize', font_text, ...
     'fontname', plot_font, ...
     'horizontalalignment', 'left', ...
     'verticalalignment', 'middle');


% ============================================================
% ENSURE CURVES REMAIN ABOVE IMAGES
% ============================================================

plot(E.RR, E.XX, '.', ...
     'color', [1 0 0], ...
     'markersize', measured_marker_size, ...
     'handlevisibility', 'off');

plot(R.RR, R.XX, '.', ...
     'color', [1 0 0], ...
     'markersize', measured_marker_size, ...
     'handlevisibility', 'off');


plot(E.R_est, E.X_est, '--', ...
     'color', [0 0 1], ...
     'linewidth', line_width_method, ...
     'handlevisibility', 'off');

plot(R.R_est, R.X_est, '--', ...
     'color', [0 0 1], ...
     'linewidth', line_width_method, ...
     'handlevisibility', 'off');


plot(E.R_cnls, E.X_cnls, '-', ...
     'color', [0 0 0], ...
     'linewidth', line_width_cnls, ...
     'handlevisibility', 'off');

plot(R.R_cnls, R.X_cnls, '-', ...
     'color', [0 0 0], ...
     'linewidth', line_width_cnls, ...
     'handlevisibility', 'off');


hold off;


% ============================================================
% EXPORT FINAL APPLE FIGURE
% ============================================================

% The figure contains raster photographs, therefore export
% the complete composition as a high-resolution PNG.

print(fig, ...
      fullfile(here, 'results', 'Fig3_apple_nyquist.png'), ...
      '-dpng', ...
      '-r600');



