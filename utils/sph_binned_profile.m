function [y_mid, u_mean] = sph_binned_profile(y_values, u_values, y_min, y_max, n_bins)
% SPH_BINNED_PROFILE 计算分箱速度剖面
%
% 输入:
%   y_values - y 坐标 [n x 1]
%   u_values - 速度值 [n x 1]
%   y_min    - y 最小值
%   y_max    - y 最大值
%   n_bins   - 分箱数量
%
% 输出:
%   y_mid    - 分箱中心 y 坐标 [n_bins x 1]
%   u_mean   - 分箱平均速度 [n_bins x 1]

    edges = linspace(y_min, y_max, n_bins + 1);
    y_mid = 0.5 * (edges(1:end-1) + edges(2:end));
    y_mid = y_mid(:);
    bin_id = discretize(y_values, edges);

    sum_u = accumarray(bin_id(~isnan(bin_id)), u_values(~isnan(bin_id)), [n_bins, 1], @sum, 0);
    cnt_u = accumarray(bin_id(~isnan(bin_id)), 1, [n_bins, 1], @sum, 0);
    u_mean = sum_u ./ max(cnt_u, 1);
    u_mean(cnt_u == 0) = NaN;
end
