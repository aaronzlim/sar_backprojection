function proj_pulse = backproject_pulse(pulse, win, nfft, fx0, fxss, pixel_ecef, srp_pos, tx_pos, rx_pos, sgn, opts)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Eryn Jaramillo, Aaron Lim, Heather Schapfel
% 9 December 2026
%
% A single iteration of the backprojection algorithm
%
% Arguments
%   pulse - Current pulse on which we perform BPA
%   win - Window used prior to the IFFT
%   nfft - IFFT size
%   fx0 - Starting RF frequency (pvp.SC0)
%   fxss - Frequency step size (pvp.SCSS)
%   pixel_ecef - ECEF coordinates for each pixel in the image
%   srp_pos - Scene reference point position in ECEF per pulse
%   tx_pos - Aircraft position during TX in ECEF per pulse
%   rx_pos - Aircraft position during RX in ECEF per pulse
%   sgn - Collect sign convention (meta.Global.SGN)
%
% Options
%   InterpMethod - Method used during interpolation with interp1
%   InterpExtrap - Extrapolation used during interpolation with interp1
%
% Returns
%   The pulse projected onto the pixel grid.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    arguments
        pulse (:,1) double
        win (:,1) double
        nfft (1,1) double
        fx0 (1,1) double
        fxss (1,1) double
        pixel_ecef (3,:) double
        srp_pos (3,:) double
        tx_pos (3,1) double
        rx_pos (3,1) double
        sgn (1,1) double
        opts.InterpMethod (1,1) string = "linear"
        opts.InterpExtrap (1,1) double = 0
        opts.SpeedOfLight (1,1) double = 299792458.0
    end

    c = opts.SpeedOfLight;

    % Move to the range compressed (time) domain
    pulse_win = pulse .* win;
    rc_pulse = fftshift(ifft(pulse_win, nfft));

    % create the slant range axis
    dR_bin = c / (2 * nfft * fxss);
    R_axis = (-nfft/2 : (nfft/2 - 1)) * dR_bin;

    % Compute the differential slant range from SRP to every ground pixel
    R_tx_pix  = sqrt(sum((pixel_ecef - tx_pos).^2, 1));
    R_rx_pix = sqrt(sum((pixel_ecef - rx_pos).^2, 1));
    R_tx_srp  = norm(srp_pos - tx_pos);
    R_rx_srp = norm(srp_pos - rx_pos);
    
    dR = 0.5 * ((R_tx_pix + R_rx_pix) - (R_tx_srp + R_rx_srp));

    % Interpolate the range compressed pulse
    dR_interp = interp1(R_axis, rc_pulse, dR, opts.InterpMethod, opts.InterpExtrap);

    % Apply phase correction using the differential slant range
    dt = 2 * dR / c;
    phase_corr = exp(-sgn*2j*pi*fx0.*dt);

    % contribution from this pulse
    proj_pulse = (dR_interp .* phase_corr);

end