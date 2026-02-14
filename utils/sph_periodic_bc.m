function [pos, wrapped] = sph_periodic_bc(pos, n_fluid, L, buffer, direction)
% SPH_PERIODIC_BC 周期性边界条件（MATLAB 层粗粒度处理）
%
% 输入:
%   pos       - 粒子位置 [n_total x 2]
%   n_fluid   - 流体粒子数量
%   L         - 周期长度
%   buffer    - 缓冲区宽度
%   direction - 方向 (1=x, 2=y)
%
% 输出:
%   pos       - 更新后的粒子位置
%   wrapped   - 是否发生了周期性包裹

    x = pos(1:n_fluid, direction);
    wrapped = false;

    % 左边界
    left_mask = (x < -buffer);
    while any(left_mask)
        x(left_mask) = x(left_mask) + L;
        wrapped = true;
        left_mask = (x < -buffer);
    end

    % 右边界
    right_mask = (x >= L + buffer);
    while any(right_mask)
        x(right_mask) = x(right_mask) - L;
        wrapped = true;
        right_mask = (x >= L + buffer);
    end

    pos(1:n_fluid, direction) = x;
end
