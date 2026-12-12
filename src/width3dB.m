function w = width3dB(x, p_db)
    % WIDTH3DB- Width between the -3 dB points either side of the peak.
    %
    % w = width3dB(x, p_db) where p_db is peak-normalized power in dB (peak = 0) and x is the sample position (m).
    % Crossings are linearly interpolated.
    arguments(Input)
        x(1, :) double
        p_db(1, :) double
    end
    
    arguments(Output)
        w(1, 1) double
    end
    
    % Index of the peak.
    [~, k0] = max(p_db);

    % Find -3dB from the left and right side.
    kl = find(p_db(1:k0) < -3, 1, "last");
    kr = k0 - 1 + find(p_db(k0:end) < -3, 1, "first");

    % If either side never drops below -3 dB, the mainlobe is wider than the cut (patch too small, or not a point-like
    % scatterer).
    if isempty(kl) || isempty(kr)
        error("width3dB:noCrossing", "Cut never drops below -3 dB; widen the patch.");
    end

    % Linear interpolation for the exact crossing positions
    xl = interp1(p_db(kl:kl+1), x(kl:kl+1), -3);
    xr = interp1(p_db(kr-1:kr), x(kr-1:kr), -3);

    % Mainlobe width between the two crossings
    w  = xr - xl;
end