function [pos, vel, rho, mass, wall_vel, drho_dt, force_prior, force, p, Vol, B, colour] = ...
    sph_sort_particles(pos, vel, rho, mass, wall_vel, drho_dt, force_prior, force, p, Vol, B, varargin)
% SPH_SORT_PARTICLES 按 Cell-Linked List 顺序排序粒子
%
% 输入:
%   pos, vel, rho, mass, wall_vel, drho_dt, force_prior, force, p, Vol, B - 粒子数据
%   colour (可选) - 颜色场
%   n_fluid   - 流体粒子数量
%   DL        - x 方向周期长度
%   h         - 光滑长度
%
% 输出:
%   排序后的粒子数据

    % 解析输入参数
    if length(varargin) == 4
        % 有颜色场: colour, n_fluid, DL, h
        colour = varargin{1};
        n_fluid = varargin{2};
        DL = varargin{3};
        h = varargin{4};
        has_colour = true;
    elseif length(varargin) == 3
        % 无颜色场: n_fluid, DL, h
        colour = [];
        n_fluid = varargin{1};
        DL = varargin{2};
        h = varargin{3};
        has_colour = false;
    else
        error('参数数量错误: 需要 13 或 14 个参数');
    end

    n_total = size(pos, 1);
    if n_fluid <= 0 || n_fluid >= n_total
        return;
    end

    idx_f = sort_subset_indices(pos(1:n_fluid, :), DL, h);
    idx = [idx_f; (n_fluid+1:n_total)'];

    pos = pos(idx, :);
    vel = vel(idx, :);
    rho = rho(idx, :);
    mass = mass(idx, :);
    wall_vel = wall_vel(idx, :);
    drho_dt = drho_dt(idx, :);
    force_prior = force_prior(idx, :);
    force = force(idx, :);
    p = p(idx, :);
    Vol = Vol(idx, :);
    B = B(idx, :);

    if has_colour
        colour = colour(idx, :);
    end
end

function idx = sort_subset_indices(pos_sub, DL, h)
    n = size(pos_sub, 1);
    if n == 0
        idx = zeros(0, 1);
        return;
    end

    cell_size = 2.0 * h;
    cx = floor(mod(pos_sub(:, 1), DL) / cell_size);
    y0 = min(pos_sub(:, 2));
    cy = floor((pos_sub(:, 2) - y0) / cell_size);
    [~, idx] = sortrows([cy, cx], [1, 2]);
end
