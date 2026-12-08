%% Add repository to path
currentDir = fileparts(mfilename('fullpath'));
parentDir = fileparts(currentDir);
addpath(genpath(parentDir));

%% User Setup

% Define the path to the data file
cphd_file = fullfile(parentDir, "data", "2023-11-19-15-11-27_UMBRA-04_CPHD.cphd");

% Define the azimuth and range samples to read
Nr = 'all'; % int or all
% Na = 512;   % int or all
chan = 1;

% Define the target center location (empty defaults to original scene
% center). [lat (deg), lon (deg), height (m HAE)]
target_lla = [40.1177206, -82.7137536, 322.1016]; 
% target_lla = [40.1172344, -82.7026038, 322.7112];

% Define the ground plane grid size
Ng = 1024;
dp = 0.25; % pixel spacing in meters

%% Read data from the CPHD file

if isnumeric(Nr)
    rcells = 1:Nr;
else
    rcells = 'all';
end

% if isnumeric(Na)
%     pulses = 1:Na;
% else
%     pulses = 'all';
% end

ph_reader = open_ph_reader(char(cphd_file));
meta = ph_reader.get_meta();
Na_full = meta.Data.Channel.NumVectors;
pulses = 1:5:Na_full; % DEBUG
% pulses = 1:50:Na_full;
% pulses = 1:506;
[cphd, pvp] = ph_reader.read_cphd(pulses,rcells,chan);
ph_reader.close();
cphd = double(cphd);

% ensure the sizes are integers
[Nr,Na] = size(cphd);

%% Define constants and read parameters from cphd file
c = 299792458.0;
fc = meta.TxRcv.RcvParameters.FreqCenter;
fs = meta.TxRcv.RcvParameters.SampleRate;
lambda = c / fc;

% Get reference information
arp_pos = 0.5 * (pvp.TxPos.' + pvp.RcvPos.'); % [3 x Na] aircraft reference point

tx_pos = pvp.TxPos.';
rx_pos = pvp.RcvPos.';

srp_pos = pvp.SRPPos.';                       % [3 x Na] scene reference point

fx0 = pvp.SC0.';
fxss = pvp.SCSS.';
sgn = double(meta.Global.SGN);

if isempty(target_lla)
    center_ecef = srp_pos(:, round(Na/2));
    center_lla = positionEcef2Geodetic(center_ecef);
else
    center_lla = target_lla.';
    if isrow(center_lla)
        center_lla = center_lla.';
    end
    center_ecef = positionGeodetic2Ecef(center_lla);
end

%% Define the local ENU ground-plane grid

lat = deg2rad(center_lla(1));
lon = deg2rad(center_lla(2));

% [3 x 1]
u_east  = [-sin(lon)         ;  cos(lon)         ; 0       ];
u_north = [-sin(lat)*cos(lon); -sin(lon)*sin(lat); cos(lat)];
u_up    = [ cos(lat)*cos(lon);  sin(lon)*cos(lat); sin(lat)];

% [Ng x Ng]
x_vec = (-Ng/2 : Ng/2 - 1) * dp;
% y_vec = (-Ng/2 : Ng/2 - 1) * dp;
y_vec = (Ng/2 : -1 : -Ng/2 + 1) * dp;
[xg, yg] = meshgrid(x_vec, y_vec);

% Map the pixels to ECEF coordinates
num_pixels = Ng*Ng;
% [3 x Ng^2]
pixel_ecef = center_ecef + u_east*xg(:).' + u_north*yg(:).';

%% Backprojection
upsample_factor = 4;
nfft = 2^nextpow2(Nr * upsample_factor);

% Window used prior to taking an IFFT
win = hamming(Nr);

% image accumulation result
img_accum = complex(zeros(1,num_pixels));

% iterate over each pulse
for p = 1:Na
    % Move to the range compressed (time) domain
    pulse_win = cphd(:,p) .* win;
    rc_pulse = fftshift(ifft(pulse_win, nfft));

    % create the slant range axis
    dR_bin = c / (2 * nfft * fxss(p));
    R_axis = (-nfft/2 : (nfft/2 - 1)) * dR_bin;

    % Compute the differential slant range from SRP to every ground pixel
    R_tx_pix  = sqrt(sum((pixel_ecef - tx_pos(:, p)).^2, 1));
    R_rx_pix = sqrt(sum((pixel_ecef - rx_pos(:, p)).^2, 1));
    R_tx_srp  = norm(srp_pos(:, p) - tx_pos(:, p));
    R_rx_srp = norm(srp_pos(:, p) - rx_pos(:, p));
    
    dR = 0.5 * ((R_tx_pix + R_rx_pix) - (R_tx_srp + R_rx_srp));

    % Interpolate the range compressed pulse
    dR_interp = interp1(R_axis, rc_pulse, dR, 'linear', 0);

    % Apply phase correction using the differential slant range
    dt = 2 * dR / c;
    phase_corr = exp(-sgn*2j*pi*fx0(p).*dt);

    % coherent accumulation
    img_accum = img_accum + (dR_interp .* phase_corr);
end

sar_image = reshape(img_accum, Ng, Ng);

%% Plot the image

img_mag_db = 20*log10(abs(sar_image)./max(abs(sar_image(:))) + eps);
contrast_limits = contrast_stretch(img_mag_db, 'stdlow', .5, 'stdhigh', 6);

plot_sar_image(...
    sar_image, ...
    'xlabel', 'Cross Range Bin', ...
    'ylabel', 'Range Bin', ...
    'clim', contrast_limits ...
);