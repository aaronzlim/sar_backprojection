%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Eryn Jaramillo, Aaron Lim, Heather Schapfel
% Synthetic Aperture Radar
% Johns Hopkins
% 2026-12-05
%
% Shift scene center to given coordinates and generate a quick-look image.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Add repository to path
currentDir = fileparts(mfilename('fullpath'));
parentDir = fileparts(currentDir);
addpath(genpath(parentDir));

% Define the path to the data file
cphd_file = fullfile(parentDir, "data", "2023-11-19-15-11-27_UMBRA-04_CPHD.cphd");

% Define some helpful unit conversions
FEET_TO_METERS = 0.3048;

% Define your two target points: [Lat (deg), Lon (deg), Alt (m)]
shift_to_target = true; % enable or disable spatial shift
target_lla = [40.1177206      , -82.7137536       , 1167*FEET_TO_METERS]; % target 1
% target_lla = [40.1172344      , -82.7026038       , 1169*FEET_TO_METERS]; % target 2

% Number of pulses to use for quick look
num_pulses = 506; % integer or 'all'

% How large to make the final chip
chip_size = 1024; 

if isnumeric(num_pulses)
    pulse_vec = 1:num_pulses;
else
    pulse_vec = 'all';
end

% Open the CPHD file
ph_reader = open_ph_reader(char(cphd_file));
meta = ph_reader.get_meta();
[phd, pvp] = ph_reader.read_cphd(pulse_vec,'all',1);
phd = double(phd);
ph_reader.close();

[Nr,Na] = size(phd);

% 2. Extract geometry and frequency parameters
c = 299792458;

arp_pos = 0.5 * (pvp.TxPos.' + pvp.RcvPos.'); % [3 x Na] aircraft reference point
srp_pos = pvp.SRPPos.';                       % [3 x Na] scene reference point

f_min = pvp.FX1.';
f_max = pvp.FX2.';
fx0  = f_min;                       % [1 x 506] starting frequency
fxss = (f_max - f_min) ./ (Nr - 1); % [1 x 506] freqeuncy step size

% Build frequency matrix [Nr x Na]
sample_idx = (0:Nr-1).';
freq_mat = fx0 + (sample_idx * fxss);

% Prepare 2D window and FFT sizes for the output chip
win_2d = hamming(Nr) * hamming(Na).';

% Keep range FFT >= Nr so range isn't truncated; pad azimuth
nfft_rng = max(chip_size, 2^nextpow2(Nr));
nfft_az  = max(chip_size, Na);

if shift_to_target
    % Convert target LLA to ECF [3 x 1]
    target_ecf = positionGeodetic2Ecef(target_lla.');
    
    % Differential slant range from original SRP to target
    R_target = sqrt(sum((arp_pos - target_ecf).^2, 1));
    R_srp    = sqrt(sum((arp_pos - srp_pos).^2, 1));
    delta_R  = R_target - R_srp;
    
    % Shift phase center (SRP) directly to target_ecf
    shift_phase = exp(2j*pi*(2*delta_R/c) .* freq_mat);
else
    shift_phase = 1;
end
phd_shifted = phd .* shift_phase .* win_2d;

% 2D IFFT
full_img = fftshift(ifft2(phd_shifted, nfft_rng, nfft_az));

%% Crop the center chip around the target
r_mid = floor(nfft_rng / 2) + 1;
a_mid = floor(nfft_az / 2) + 1;
half  = chip_size / 2;
chip_img = full_img((r_mid - half):(r_mid + half - 1), ...
                    (a_mid - half):(a_mid + half - 1));

% Display the chip
plot_sar_image(chip_img, 'xlabel', 'Cross-Range Bin', 'ylabel', 'Range Bin', 'clim', [-50 0]);
