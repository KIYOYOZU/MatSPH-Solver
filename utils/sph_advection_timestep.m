function Dt = sph_advection_timestep(vel, force, force_prior, mass, h, mu, rho0, U_ref)
% SPH_ADVECTION_TIMESTEP 计算对流时间步长
%
% 输入:
%   vel         - 粒子速度 [n_total x 2]
%   force       - 当前时刻力 [n_total x 2]
%   force_prior - 前一时刻力 [n_total x 2]
%   mass        - 粒子质量 [n_total x 1]
%   h           - 光滑长度
%   mu          - 动力粘度
%   rho0        - 参考密度
%   U_ref       - 参考速度
%
% 输出:
%   Dt          - 对流时间步长

    viscous_speed = mu / (rho0 * h);
    speed_ref = max(viscous_speed, U_ref);

    v_mag = vecnorm(vel, 2, 2);
    v_max = max(v_mag);

    acc_vec = (force + force_prior) ./ mass;
    acc_mag = vecnorm(acc_vec, 2, 2);
    acc_max = max(4.0 * h * acc_mag);

    speed_max = max(sqrt(max(v_max^2, acc_max)), speed_ref);
    speed_max = max(speed_max, 1e-12);
    Dt = 0.1 * h / speed_max;  % 降低 CFL 系数从 0.25 到 0.1
end
