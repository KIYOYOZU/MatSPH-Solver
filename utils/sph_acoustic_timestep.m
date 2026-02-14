function dt = sph_acoustic_timestep(vel, c_f, h, remain)
% SPH_ACOUSTIC_TIMESTEP 计算声学时间步长
%
% 输入:
%   vel    - 粒子速度 [n_total x 2]
%   c_f    - 人工声速
%   h      - 光滑长度
%   remain - 剩余时间
%
% 输出:
%   dt     - 声学时间步长

    signal = c_f + vecnorm(vel, 2, 2);
    max_signal = max(signal);
    max_signal = max(max_signal, 1e-12);
    dt = min(0.6 * h / max_signal, remain);
    dt = max(dt, 1e-12);
end
