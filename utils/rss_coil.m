function x = rss_coil(x, dim)
% root of sum of square for coil combination

    x = sqrt( sum(abs(x).^2, dim) );

end

