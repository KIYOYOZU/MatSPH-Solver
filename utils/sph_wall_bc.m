function pos = sph_wall_bc(pos, n_fluid, L, dp, direction)
% SPH_WALL_BC 壁面边界条件（防穿透）
%
% 粒子到壁面距离 < 0.25*dp 时，弹回到 0.5*dp 处
%
% 输入:
%   pos       - 粒子位置 [n_total x 2]
%   n_fluid   - 流体粒子数量
%   L         - 通道长度
%   dp        - 粒子间距
%   direction - 方向 (1=x, 2=y)
%
% 输出:
%   pos       - 更新后的粒子位置

    dist_min = 0.25 * dp;
    half_dp = 0.5 * dp;
    x = pos(1:n_fluid, direction);

    % 下壁面 (x=0)
    too_close_bottom = (x < dist_min);
    if any(too_close_bottom)
        pos(too_close_bottom, direction) = half_dp;
    end

    % 上壁面 (x=L)
    dist_top = L - x;
    too_close_top = (dist_top < dist_min);
    if any(too_close_top)
        pos(too_close_top, direction) = L - half_dp;
    end
end
