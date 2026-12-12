%% User Setup

% Define the path to the data file
cphd_file = fullfile("data", "2023-11-19-15-11-27_UMBRA-04_CPHD.cphd");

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

% Resolution measurement (impulse response of a point-like scatterer)
measure_resolution = true;
ipr_point_en   = [-4.00; -7.75]; % [east; north] (m) of the point to measure.
ipr_half_width = 1.5;  % half-width of the fine patch (m)
ipr_spacing    = 0.02; % patch pixel spacing (m)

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

fprintf("Finished backprojection in %0.2f %s.\n", proc_time, units);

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
exportgraphics(gcf, fullfile("images", save_name));
set(gcf, 'WindowState', 'normal');

%% Resolution measurement
if measure_resolution
    % Theoretical resolution from the collection geometry
    fc     = mean(fx0 + fxss*(Nr-1)/2); % center frequency (Hz)
    lambda = c / fc;
    bw     = mean(fxss) * Nr; % processed bandwidth (Hz)

    ecef2enu = transpose([u_east, u_north, u_up]); % rotates an ECEF vector into ENU
    sat_pos  = (tx_pos + rx_pos) / 2; % [3 x Na]
    los      = sat_pos - center_ecef; % line of sight vector from target to satellite
    los      = los ./ vecnorm(los, 2, 1);
    los_enu  = ecef2enu * los; % [3 x Na]

    % Select the center pulse line of sight vector.
    u_center = los_enu(:, round(Na/2));

    % Calculate the grazing angle from the center pulse.
    grazing = asin(u_center(3));

    % Horizontal direction pointing toward the satellite (i.e. ground-range direction (E,N)).
    r_hat   = u_center(1:2) / norm(u_center(1:2));

    % The cross-range direction on the ground (i.e. azimuth direction (E,N)).
    a_hat   = [-r_hat(2); r_hat(1)];

    % The 3D aperture angle.
    d_theta = acos(dot(los_enu(:,1), los_enu(:,end)));

    % Theoretical resolutions.
    res_rg_est = 1.30 * c / (2*bw) / cos(grazing); % Hamming window, ground plane
    res_az_est = 0.886 * lambda / (2*d_theta);
    
    fprintf("Grazing = %.2f deg, aperture = %.3f deg, BW = %.1f MHz\n", ...
        rad2deg(grazing), rad2deg(d_theta), bw/1e6);

    % Hand-picked a point-like scatterer in the image.
    mag = abs(sar_image);

    xc = ipr_point_en(1);
    yc = ipr_point_en(2);

    % Convert the picked East/North position to the nearest chip pixel.
    [~, jc] = min(abs(x_vec - xc));
    [~, ic] = min(abs(y_vec - yc));

    % The picked position is only approximate, so search a small window around it for the brightest pixel (the
    % scatterer's actual peak).
    w    = 8; % search +/-2 m
    rows = max(ic-w,1):min(ic+w,Ng);
    cols = max(jc-w,1):min(jc+w,Ng);

    % Get the (row, column) position within that sub-image.
    [~, k]   = max(mag(rows,cols), [], "all", "linear");
    [ii, jj] = ind2sub([numel(rows), numel(cols)], k);

    % Map the sub-image position back to full-chip row/column indices
    ic = rows(ii);
    jc = cols(jj);

    % The center of the fine re-backprojected patch.
    pk_en = [x_vec(jc); y_vec(ic)];

    % Re-backproject a fine patch aligned with range/azimuth
    s = -ipr_half_width : ipr_spacing : ipr_half_width;
    [U, V] = meshgrid(s, s);
    e_pts = pk_en(1) + U*r_hat(1) + V*a_hat(1);
    n_pts = pk_en(2) + U*r_hat(2) + V*a_hat(2);
    fine_ecef = center_ecef + u_east*transpose(e_pts(:)) + u_north*transpose(n_pts(:));

    fine_image = backprojection( ...
        cphd, fx0, fxss, fine_ecef, srp_pos, tx_pos, rx_pos, sgn, ...
        "Window", win, "Nfft", nfft, "SpeedOfLight", c);
    fine_image = reshape(fine_image, size(U));

    % Cuts through the peak and -3 dB widths
    power_image = abs(fine_image).^2;

    % Re-locate the peak on the grid with finer accuracy.
    [~, k]   = max(power_image, [], "all", "linear");
    [iv, iu] = ind2sub(size(power_image), k);

    % Peak-normalized power profile in dB along the range and azimuth.
    rg_cut = 10*log10(power_image(iv, :) / power_image(iv, iu));
    az_cut = 10*log10(power_image(:, iu) / power_image(iv, iu));

    % Measured resolution.
    res_rg = width3dB(s, rg_cut);
    res_az = width3dB(s, az_cut.');

    % Print measured and estimated resolutions.
    fprintf("Range:   measured %.3f m, estimated %.3f m\n", res_rg, res_rg_est);
    fprintf("Azimuth: measured %.3f m, estimated %.3f m\n", res_az, res_az_est);

    % ---- Figure for the report ----
    figure("Position", [100 100 1200 360]);

    subplot(1,3,1);
    imagesc(s, s, 10*log10(pf/max(pf(:)))); 
    axis xy image;
    colormap gray; 
    clim([-40 0]); 
    colorbar;
    xlabel("Range (m)"); 
    ylabel("Azimuth (m)"); 
    title("Point response (dB)")

    subplot(1,3,2);
    plot(s, rg_cut); 
    hold on; 
    yline(-3, "--"); 
    grid on; 
    ylim([-45 1]);
    xlabel("Range (m)"); 
    ylabel("dB");
    title(sprintf("Range: %.3f m", res_rg));

    subplot(1,3,3)
    plot(s, az_cut); 
    hold on; 
    yline(-3, "--"); 
    grid on; 
    ylim([-45 1]);
    xlabel("Azimuth (m)");
    ylabel("dB"); 
    title(sprintf("Azimuth: %.3f m", res_az));
end