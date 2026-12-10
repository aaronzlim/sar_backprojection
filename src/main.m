%% Add repository to path
currentDir = fileparts(mfilename('fullpath'));
parentDir = fileparts(currentDir);
addpath(genpath(parentDir));

%% User Setup

% Define the path to the data file
cphd_file = fullfile(parentDir, "data", "2023-11-19-15-11-27_UMBRA-04_CPHD.cphd");

% Define the samples to read.
% The full matrix is [26243 x 25282]
rcells = 'all'; % range or 'all'
pulses = 'all'; % range or 'all'
chan = 1;

% Target center location (empty defaults to original scene center). 
% [lat (deg), lon (deg), height (m HAE)]
target_lla = [40.1177206, -82.7137536, 322.1016]; 
% target_lla = [40.1172344, -82.7026038, 322.7112];

% Define the ground plane grid size
Ng = 512;
dp = 0.25; % pixel spacing in meters

%% Read data from the CPHD file
fprintf('Reading CPHD file %s\n', cphd_file);
ph_reader = open_ph_reader(char(cphd_file));
meta = ph_reader.get_meta();
[cphd, pvp] = ph_reader.read_cphd(pulses,rcells,chan);
ph_reader.close();
cphd = double(cphd);

% Get number of range cells and pulses read
[Nr,Na] = size(cphd);

%% Define constants
c = 299792458.0;

% Get reference information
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

fprintf('Starting backprojection on %d pulses...\n', Na);
fprintf('canUseParallelPool = %d\n', canUseParallelPool);
tic
sar_image = backprojection(...
    cphd, fx0, fxss, pixel_ecef, srp_pos, tx_pos, rx_pos, sgn, ...
    "Window", win, "Nfft", nfft, "SpeedOfLight", c ...
);
proc_time = toc;
if proc_time > 3600
    proc_time = proc_time / 3600;
    units = 'hrs';
elseif proc_time > 60
    proc_time = proc_time / 60;
    units = 'min';
else
    units = 's';
end

fprintf('Finished backprojection in %0.2f %s.\n', round(toc), units);

%% Plot the image

fprintf('Generating image...\n')

img_mag_db = 20*log10(abs(sar_image)./max(abs(sar_image(:))) + eps);
contrast_limits = contrast_stretch(img_mag_db, 'stdlow', .5, 'stdhigh', 5);

plot_sar_image(...
    sar_image, ...
    'title', sprintf('[%dmx%dm] LLA: (%f deg, %f deg, %f m HAE)', dp*Ng, dp*Ng, target_lla(1), target_lla(2), target_lla(3)), ...
    'xlabel', 'Cross Range Bin', ...
    'ylabel', 'Range Bin', ...
    'clim', contrast_limits ...
);

%% Save the image to a file in the images folder
dt = datetime;
save_name = sprintf("sar_image_%d-%d-%d_%d-%d-%d.png", dt.Year, dt.Month, dt.Day, dt.Hour, dt.Minute, round(dt.Second));
set(gcf, 'WindowState', 'maximized');
exportgraphics(gcf, fullfile(parentDir, "images", save_name));
set(gcf, 'WindowState', 'normal');
