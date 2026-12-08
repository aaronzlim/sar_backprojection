function c = contrast_stretch(img, opts)
% Computes the colormap limits to apply to an image

    arguments
        img double {mustBeNumeric}
        opts.StdLow (1,1) double {mustBeNumeric} = 0.5
        opts.StdHigh (1,1) double {mustBeNumeric} = 3
    end
    mu = mean(img(:));
    sigma = std(img(:));

    lower_limit = mu - opts.StdLow * sigma;
    upper_limit = mu + opts.StdHigh * sigma;

    c = [lower_limit, upper_limit];
end