function cole_plot_fig2(results_dir, dataset_id, RR, XX, R_fit, X_fit, noise_R, noise_X)
% ============================================================
% COLE_PLOT_FIG2  Fig. 2 of the manuscript: (a) distribution of the
%                applied perturbations (Z1), (b)-(d) Nyquist plots of
%                Z1-Z3 with the curves of the proposed method.
%                Writes Fig2a_histogram_Z1.pdf, Fig2b..d_Nyquist_Zx.pdf.
% ============================================================

fig_width_cm  = 8.6;
fig_height_cm = 6.6;
font_axis = 10; font_label = 11; font_legend = 9; font_panel = 10;
plot_font = 'Times';

set(0, 'defaultaxesfontname', plot_font);
set(0, 'defaulttextfontname', plot_font);
set(0, 'defaultaxesfontsize', font_axis);

if dataset_id == 1
    RD_all = 100 * [noise_R(:); noise_X(:)];
    f = figure('visible', 'off');
    cole_fig_size(f, fig_width_cm, fig_height_cm);
    bins = -2:0.20:2;
    h = hist(RD_all, bins);
    plot(bins, h, '-o', 'color', [0 0 0], 'linewidth', 1.1, 'markersize', 3.5, 'markerfacecolor', [0 0 0]);
    hold on; yl = ylim; plot([0 0], yl, ':', 'color', [0 0 0]); hold off;
    xlabel('Relative deviation (%)', 'fontsize', font_label);
    ylabel('Number of values', 'fontsize', font_label);
    set(gca, 'linewidth', 0.8, 'box', 'on', 'tickdir', 'in', 'ticklength', [0.025 0.025]);
    xlim([-2 2]);
    print(f, fullfile(results_dir, 'Fig2a_histogram_Z1.pdf'), '-dpdfcrop');
    close(f);
end

f = figure('visible', 'off');
cole_fig_size(f, fig_width_cm, fig_height_cm);
h_ref = plot(RR, XX, '-o', 'color', [1 0 0], 'linewidth', 1.4, 'markersize', 3.5, 'markerfacecolor', [1 0 0]);
hold on;
h_est = plot(R_fit, X_fit, '--', 'color', [0 0 1], 'linewidth', 1.4);
hold off;
xlabel('Real part of impedance (\Omega)', 'fontsize', font_label);
ylabel('-Imaginary part of impedance (\Omega)', 'fontsize', font_label);
set(gca, 'linewidth', 0.8, 'box', 'on', 'tickdir', 'in', 'ticklength', [0.025 0.025]);
xl = xlim; yl = ylim;
text(xl(1) + 0.04*(xl(2)-xl(1)), yl(2) - 0.06*(yl(2)-yl(1)), sprintf('Z_{%d}', dataset_id), ...
     'fontsize', font_panel, 'verticalalignment', 'top');
leg = legend([h_ref h_est], {'Synthetic data', 'Estimated'}, 'location', 'southwest');
set(leg, 'fontsize', font_legend, 'box', 'off');
print(f, fullfile(results_dir, sprintf('Fig2%c_Nyquist_Z%d.pdf', char('a' + dataset_id), dataset_id)), '-dpdfcrop');
close(f);

end


function cole_fig_size(f, w, h)
set(f, 'units', 'centimeters', 'position', [2 2 w h], 'paperunits', 'centimeters', ...
    'papersize', [w h], 'paperposition', [0 0 w h], 'color', 'w');
end
