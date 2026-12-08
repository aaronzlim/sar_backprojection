%% Add repository to path
currentDir = fileparts(mfilename('fullpath'));
parentDir = fileparts(currentDir);
addpath(genpath(parentDir));

%% User Setup
% Define the path to the data file
cphd_file = fullfile(parentDir, "data", "2023-11-19-15-11-27_UMBRA-04_CPHD.cphd");

%% Read data from the CPHD file
% Initialize file read
ph_reader   = open_ph_reader(char(cphd_file));
meta        = ph_reader.get_meta();
Na_full     = meta.Data.Channel.NumVectors;

%% CONFIGURATION VALUES 
% Define the ground plane grid size and the pulse groups for processing
% Define the target center location (empty defaults to original scene
% center). [lat (deg), lon (deg), height (m HAE))]

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
debug = 0;
if debug
    pulse_step = 50;
    Ng         = 1024;
    target_lla = [40.1177206, -82.7137536, 322.1016]; 
    % target_lla = [40.1172344, -82.7026038, 322.7112];

else
    pulse_step = 1;   % driven by collab 12 requirement
    Ng         = 512; % driven by collab 12 requirement
    target_lla = [40.1177206, -82.7137536, 322.1016];
    %target_lla = [40.1177206, -82.7137536, 322.1016; 
                  %40.1172344, -82.7026038, 322.7112];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pulses       = 1:pulse_step:Na_full;
total_pulses = numel(pulses);
pulsegroups  = 1000; % number of pulses to process at a time
dp           = 0.25; % pixel spacing in meters
num_pixels   = Ng*Ng;

% Define the azimuth and range samples to read
rcells   = 'all'; % int or all
chan     = 1;

% tmp read to get Nr from data quicky
[tmpData, ~] = ph_reader.read_cphd(1,rcells,chan);
Nr = size(tmpData,1);

if isnumeric(Nr)
    rcells = 1:Nr;
else
   rcells = 'all';
end

%% Define constants and read parameters from cphd file
c      = 299792458.0;
fc     = meta.TxRcv.RcvParameters.FreqCenter;
fs     = meta.TxRcv.RcvParameters.SampleRate;
sgn    = double(meta.Global.SGN);
lambda = c / fc;

upsample_factor = 4;
nfft            = 2^nextpow2(Nr * upsample_factor);
win             = hamming(Nr);  % Window used prior to taking an IFFT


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

%% Define the local ENU ground-plane grid for each coordinate

img_accum  = cell(size(target_lla,1),1);

% [Ng x Ng] 
x_vec = (-Ng/2 : Ng/2 - 1) * dp;
% y_vec = (-Ng/2 : Ng/2 - 1) * dp;
y_vec = (Ng/2 : -1 : -Ng/2 + 1) * dp;
[xg, yg] = meshgrid(x_vec, y_vec);

for t = 1:size(target_lla,1)
    current_target_lla = target_lla (t,:).';
    lat = deg2rad(current_target_lla(1));
    lon = deg2rad(current_target_lla(2));
    center_ecef = positionGeodetic2Ecef(current_target_lla);
    % [3 x 1]
    u_east  = [-sin(lon)         ;  cos(lon)         ; 0       ];
    u_north = [-sin(lat)*cos(lon); -sin(lat)*sin(lon); cos(lat)];

    %  Map the pixels to ECEF coordinates
    img_accum{t} = complex(zeros(1,num_pixels));  % image accumulation result
    % [3 x Ng^2]
    pixel_ecef{t} = center_ecef + u_east*xg(:).' + u_north*yg(:).';
end
%% Backprojection

% iterate over each pulse
for group = 1:pulsegroups:total_pulses
    % read the subset of pulses
    subset_pulse_idx = pulses(group:min(group+pulsegroups-1, total_pulses));
    [cphd,pvp]       = ph_reader.read_cphd(subset_pulse_idx, rcells,chan);
    cphd             = double(cphd);
    Nc               = size(cphd,2);
    % ensure the sizes are integers
    %[Nr,Na] = size(cphd);

    % Get reference information per pulse group
    arp_pos = 0.5 * (pvp.TxPos.' + pvp.RcvPos.'); % [3 x Na] aircraft reference point

    % Transpose 
    tx_pos  = pvp.TxPos.';
    rx_pos  = pvp.RcvPos.';
    srp_pos = pvp.SRPPos.';                       % [3 x Na] scene reference point
    fx0     = pvp.SC0.';
    fxss    = pvp.SCSS.';
    
    
   % Move to the range compressed (time) domain
    pulse_win = cphd.* win;
    rc_pulsegroup = fftshift(ifft(pulse_win, nfft,1),1);
    for p = 1:Nc
        rc_pulse = rc_pulsegroup(:,p);
        % create the slant range axis
        dR_bin = c / (2 * nfft * fxss(p));
        R_axis = (-nfft/2 : (nfft/2 - 1)) * dR_bin;

        % Compute the differential slant range from SRP to every ground pixel
        % Per pulse calculation independent on target location
        R_tx_srp  = norm(srp_pos(:, p) - tx_pos(:, p));
        R_rx_srp  = norm(srp_pos(:, p) - rx_pos(:, p));
        
        % Iterate per target pixel ecef location and save in cell per target location
        for target   = 1:size(target_lla,1)
            R_tx_pix = sqrt(sum((pixel_ecef{target} - tx_pos(:, p)).^2, 1));
            R_rx_pix = sqrt(sum((pixel_ecef{target} - rx_pos(:, p)).^2, 1));
    
            dR = 0.5 * ((R_tx_pix + R_rx_pix) - (R_tx_srp + R_rx_srp));

             % Interpolate the range compressed pulse
            dR_interp = interp1(R_axis, rc_pulse, dR, 'linear', 0);

            % Apply phase correction using the differential slant range
            dt = 2 * dR / c;
            phase_corr = exp(-sgn*2j*pi*fx0(p).*dt);

            % coherent accumulation per target location
            img_accum{target} =  img_accum{target} + (dR_interp .* phase_corr);
        end
    end
end

ph_reader.close();

%% Plot the image
for img = 1:size(target_lla,1)
    sar_image = reshape(img_accum{img}, Ng, Ng);
    plot_sar_image(rot90(sar_image,0));        
end

