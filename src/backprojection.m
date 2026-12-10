function img = backprojection(cphd, fx0, fxss, pixel_ecef, srp_pos, tx_pos, rx_pos, sgn, opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Eryn Jaramillo, Aaron Lim, Heather Schapfel
% 9 December 2026
%
% Performs backprojection on a matrix of compensated phase history data
% (CPHD). The matrix has dimensions [range_cells x pulses].
%
% Arguments
%   cphd - Matrix of compensated phase history data.
%   fx0  - Staring RF frequency (pvp.SC0)
%   fxss - Frequency step size (pvp.SCSS)
%   pixel_ecef - ECEF position of each pixel in the image
%   srp_pos - Scene reference point positions in ECEF per pulse
%   tx_pos - Aircraft position in ECEF per pulse
%   rx_pos - Aircraft position in ECEF per pulse
%   sgn - Collect sign convention (meta.Global.SGN)
%
% Options
%   Window - Pulse window prior to IFFT (Defaults to hamming)
%   Nfft - IFFT size (Defaults to 2^nextpow2()*4)
%   InterpMethod - Interpolation method used with interp1 (Defaults to linear)
%   InterpExtrap - Extrapolation value used with interp1 (defaults to 0)
%
% Returns
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    arguments
        cphd (:,:) double
        fx0 (1,:) double
        fxss (1,:) double
        pixel_ecef (3,:) double
        srp_pos (3,:) double
        tx_pos (3,:) double
        rx_pos (3,:) double
        sgn (1,1) double
        opts.Window (:,1) double = []
        opts.Nfft (1,1) double {mustBeInteger} = -1
        opts.InterpMethod (1,1) string = "linear"
        opts.InterpExtrap (1,1) double = 0
        opts.SpeedOfLight (1,1) double = 299792458.0
    end

    c = opts.SpeedOfLight;

    % Nr = Number of range cells
    % Np = Number of pulses
    [Nr, Np] = size(cphd);
    % Ng = Grid size
    Ng = ceil(sqrt(size(pixel_ecef,2)));
    
    if isempty(opts.Window)
        win = hamming(Nr);
    elseif length(opts.Window) ~= Nr
        error('Window must be length size(cphd,1).');
    else
        win = opts.Window;
    end
    
    if opts.Nfft < 0
        % Default to 4x oversampling
        nfft = 2^nextpow2(Nr * 4);
    else
        nfft = opts.Nfft;
    end
    
    interp_method = opts.InterpMethod;
    interp_extrap = opts.InterpExtrap;
    
    sgn = sign(sgn);
    
    img_flat = complex(zeros(1,Ng^2));
    
    if canUseParallelPool
        parfor p = 1 : Np
            proj_pulse = backproject_pulse( ...
                cphd(:,p), ...
                win, ...
                nfft, ...
                fx0(p), ...
                fxss(p), ...
                pixel_ecef, ...
                srp_pos(:,p), ...
                tx_pos(:,p), ...
                rx_pos(:,p), ...
                sgn, ...
                "InterpMethod", interp_method, ...
                "InterpExtrap", interp_extrap, ...
                "SpeedOfLight", c ...
            );
    
            img_flat = img_flat + proj_pulse;
        end
    else
        for p = 1 : Np
            proj_pulse = backproject_pulse( ...
                cphd(:,p), ...
                win, ...
                nfft, ...
                fx0(p), ...
                fxss(p), ...
                pixel_ecef, ...
                srp_pos(:,p), ...
                tx_pos(:,p), ...
                rx_pos(:,p), ...
                sgn, ...
                "InterpMethod", interp_method, ...
                "InterpExtrap", interp_extrap, ...
                "SpeedOfLight", c ...
            );
    
            img_flat = img_flat + proj_pulse;
        end
    end

    img = reshape(img_flat, Ng, Ng);

end