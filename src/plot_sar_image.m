%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Eryn Jaramillo, Aaron Lim, Heather Schapfel
% Synthetic Aperture Radar
% Johns Hopkins University
% 2026-12-02
%
%   Displays the normalized log-magnitude SAR image in decibels.
%
%   PLOT_SAR_IMAGE(SAR_IMAGE)
%   PLOT_SAR_IMAGE(SAR_IMAGE,x,y)
%   PLOT_SAR_IMAGE(...,Name,Value) specifies optional name/value
%   arguments:
%       Title       - Figure title, specified as a string. Defaults to 
%                     "SAR Image".
%       Xlabel      - Optional label for x-axis.
%       Ylabel      - Optional label for y-axis.
%       Clim        - Two-element vector specifying color limits in dB.
%                     Defaults to [-45 0].
%       Colormap    - Colormap name, specified as a string. Defaults to gray.
%       FigureColor - Figure color. Defaults to white.
%       Theme       - Figure theme. Defaults to light if supported.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function plot_sar_image(sar_image, x, y, opts)

    arguments
        sar_image {mustBeMatrix,mustBeNumeric}
        x {mustBeNumeric} = []
        y {mustBeNumeric} = []
        opts.Title (1,1) string = "SAR Image"
        opts.Xlabel (1,1) string = ""
        opts.Ylabel (1,1) string = ""
        opts.Clim (1,2) {mustBeNumeric} = [-45 0]
        opts.Colormap (1,1) string = "gray"
        opts.FigureColor (1,1) string = "white"
        opts.Theme (1,1) string = "light"
    end

    if isempty(x)
        x = 0 : size(sar_image,2)-1;
    end
    if isempty(y)
        y = 0 : size(sar_image,1)-1;
    end

    figure('color', opts.FigureColor);
    imagesc(x, y, 20 * log10(abs(sar_image) / max(abs(sar_image(:)))));
    clim(opts.Clim);
    title(opts.Title);
    xlabel(opts.Xlabel);
    ylabel(opts.Ylabel);
    colormap(opts.Colormap);
    cbar = colorbar;
    cbar.Label.String = ("Magnitude (dB)");
    axis image;
    try
        theme(opts.Theme);
    catch
        % If not supported, do nothing
    end

end