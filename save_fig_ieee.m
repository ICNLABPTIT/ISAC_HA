function save_fig_ieee(fig, outpath)
%SAVE_FIG_IEEE Save figure to PDF and PNG using best available method.
%   save_fig_ieee(gcf, 'figs/nmse_vs_update');
% Creates figs/nmse_vs_update.pdf and .png

[folder, base, ~] = fileparts(outpath);
if ~isempty(folder) && ~exist(folder,'dir')
    mkdir(folder);
end

pdf_path = fullfile(folder, [base '.pdf']);
png_path = fullfile(folder, [base '.png']);

% Use exportgraphics if available (R2020a+), else fall back to print.
if exist('exportgraphics','file') == 2
    exportgraphics(fig, pdf_path, 'ContentType','vector');
    exportgraphics(fig, png_path, 'Resolution',300);
else
    set(fig,'PaperPositionMode','auto');
    print(fig, pdf_path, '-dpdf', '-painters');
    print(fig, png_path, '-dpng', '-r300');
end
end
