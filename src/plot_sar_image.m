%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Eryn Jaramillo, Aaron Lim, Heather Schapfel
% Synthetic Aperture Radar
% Johns Hopkins University
% 2026-12-02
%
%   PLOT_SAR_IMAGE(SAR_IMAGE) displays the normalized log-magnitude SAR
%   image in decibels.
%
%   PLOT_SAR_IMAGE(SAR_IMAGE,Name=Value) specifies optional name/value
%   arguments:
%       Title    - Figure title, specified as a string. Defaults to 
%                  "SAR Image".
%       Clim     - Two-element vector specifying color limits in dB.
%                  Defaults to [-45 0].
%       Colormap - Colormap name, specified as a string. Defaults to gray.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function plot_sar_image(sar_image, opts)

    arguments
        sar_image {mustBeMatrix,mustBeNumeric}
        opts.Title (1,1) string = "SAR Image"
        opts.Clim (1,2) {mustBeNumeric} = [-45 0]
        opts.Colormap (1,1) string = "gray"
    end

    figure('color', 'white');
    imagesc(20 * log10(abs(sar_image) / max(abs(sar_image(:)))));
    colormap(opts.Colormap);
    clim(opts.Clim);
    colorbar;
    axis image;
    title(opts.Title);

end