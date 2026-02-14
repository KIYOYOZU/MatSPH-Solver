%% SPH_KH.m
% Kelvin-Helmholtz Instability using SPH

clear; clc; close all;

fprintf('SPH Kelvin-Helmholtz Instability\n');

% 路径设置
case_dir = fileparts(mfilename('fullpath'));
if isempty(case_dir)
    case_dir = pwd;
end
project_root = fileparts(fileparts(case_dir));  % 上两级目录

% 添加工具函数和 MEX 路径
addpath(fullfile(project_root, 'utils'));
addpath(fullfile(project_root, 'build'));

build_dir = fullfile(project_root, 'build');
mex_dir = fullfile(project_root, 'mex');
config_path = fullfile(case_dir, 'config_kh.ini');
restart_path = fullfile(case_dir, 'restart_kh.mat');
result_png = fullfile(case_dir, 'SPH_KH_result.png');

if ~exist(build_dir, 'dir')
    mkdir(build_dir);
end

%% S1: MEX 自动编译
neighbor_mex_name = 'sph_neighbor_search_mex';
physics_mex_name = 'sph_physics_mex';
ensure_mex_compiled(fullfile(mex_dir, 'sph_neighbor_search_mex.c'), neighbor_mex_name, build_dir);
ensure_mex_compiled(fullfile(mex_dir, 'sph_physics_mex.c'), physics_mex_name, build_dir);

%% S2: INI 读取 + 参数计算
cfg = parse_ini(config_path);

Lx = get_ini_numeric(cfg, 'physical', 'Lx');
Ly = get_ini_numeric(cfg, 'physical', 'Ly');
dp = get_ini_numeric(cfg, 'physical', 'dp');
rho1 = get_ini_numeric(cfg, 'physical', 'rho1');
rho2 = get_ini_numeric(cfg, 'physical', 'rho2');
v1 = get_ini_numeric(cfg, 'physical', 'v1');
v2 = get_ini_numeric(cfg, 'physical', 'v2');
nu = get_ini_numeric(cfg, 'physical', 'nu');
c_f = get_ini_numeric(cfg, 'physical', 'c_f');
delta = get_ini_numeric(cfg, 'physical', 'delta');
delta_y = get_ini_numeric(cfg, 'physical', 'delta_y');
lambda = get_ini_numeric(cfg, 'physical', 'lambda');

t_end = get_ini_numeric(cfg, 'simulation', 'end_time');
output_interval = get_ini_numeric(cfg, 'simulation', 'output_interval');
sort_interval = round(get_ini_numeric(cfg, 'simulation', 'sort_interval'));
restart_from_file = round(get_ini_numeric(cfg, 'simulation', 'restart_from_file'));

% 数值稳定性参数
transport_interval = round(get_ini_numeric(cfg, 'numerical', 'transport_correction_interval', 10));
density_reset_interval = round(get_ini_numeric(cfg, 'numerical', 'density_reset_interval', 50));
riemann_limiter_slope = get_ini_numeric(cfg, 'numerical', 'riemann_limiter_slope', 100.0);
transport_coeff = get_ini_numeric(cfg, 'numerical', 'transport_correction_coeff', 0.2);

% 计算派生参数
h = 1.3 * dp;
rho_m = (rho1 - rho2) / 2.0;
rho0 = 0.5 * (rho1 + rho2);
v_m = (v1 - v2) / 2.0;
U_bulk = 0.5 * (abs(v1) + abs(v2));
k_w = 2.0 * pi / lambda;
mu = rho0 * nu;
p0 = rho0 * c_f^2;
inv_sigma0 = dp^2;

fprintf('参数: Lx=%.3f, Ly=%.3f, dp=%.4f, h=%.4f\n', Lx, Ly, dp, h);
fprintf('参数: rho1=%.3f, rho2=%.3f, rho0=%.3f, mu=%.3e, c_f=%.3f\n', rho1, rho2, rho0, mu, c_f);
fprintf('参数: v1=%.3f, v2=%.3f, U_bulk=%.3f, delta=%.4f, delta_y=%.4f\n', v1, v2, U_bulk, delta, delta_y);
fprintf('仿真: end_time=%.3f, output_interval=%.3f, sort_interval=%d\n', t_end, output_interval, sort_interval);

if sort_interval <= 0
    error('sort_interval 必须为正整数。');
end

%% S3: 粒子初始化（双剪切层 + 指数型过渡）
x_fluid = (dp/2 : dp : Lx - dp/2)';
y_fluid = (dp/2 : dp : Ly - dp/2)';
[X_fluid, Y_fluid] = meshgrid(x_fluid, y_fluid);
pos = [X_fluid(:), Y_fluid(:)];
n_fluid = size(pos, 1);
n_total = n_fluid;

fprintf('粒子数: n_fluid=%d, n_total=%d\n', n_fluid, n_total);

% 初始化数组
vel = zeros(n_total, 2);
rho = zeros(n_total, 1);
colour = zeros(n_total, 1);  % 被动标量

% 双剪切层 + 指数型过渡
for i = 1:n_total
    x = pos(i, 1);
    y = pos(i, 2);

    % 分四个区域定义初始条件
    if y >= 0.0 && y < 0.25  % 下外层
        rho_val = rho1 - rho_m * exp((y - 0.25) / delta);
        vx_base = v1 - v_m * exp((y - 0.25) / delta);
        colour_val = rho1 - rho_m * exp((y - 0.25) / delta);
    elseif y >= 0.25 && y < 0.5  % 下内层
        rho_val = rho2 + rho_m * exp((0.25 - y) / delta);
        vx_base = v2 + v_m * exp((0.25 - y) / delta);
        colour_val = rho2 + rho_m * exp((0.25 - y) / delta);
    elseif y >= 0.5 && y < 0.75  % 上内层
        rho_val = rho2 + rho_m * exp((y - 0.75) / delta);
        vx_base = v2 + v_m * exp((y - 0.75) / delta);
        colour_val = rho2 + rho_m * exp((y - 0.75) / delta);
    else  % 上外层
        rho_val = rho1 - rho_m * exp((0.75 - y) / delta);
        vx_base = v1 - v_m * exp((0.75 - y) / delta);
        colour_val = rho1 - rho_m * exp((0.75 - y) / delta);
    end

    % 扰动：v_y(x) = delta_y * sin(k_w * x)
    vy_perturbation = delta_y * sin(k_w * x);

    % 设置变量
    rho(i) = rho_val;
    vel(i, 1) = vx_base;
    vel(i, 2) = vy_perturbation;
    colour(i) = colour_val;
end

mass = rho * dp^2;
wall_vel = zeros(n_total, 2);
drho_dt = zeros(n_total, 1);
force_prior = zeros(n_total, 2);
force = zeros(n_total, 2);
p = zeros(n_total, 1);
Vol = zeros(n_total, 1);
B = zeros(n_total, 2, 2);

t = 0.0;
step = 0;

config_signature = create_config_signature(Lx, Ly, dp, rho0, mu, 0.0, c_f, t_end, output_interval, sort_interval);

%% S4: 重启文件处理
if restart_from_file && exist(restart_path, 'file')
    fprintf('从重启文件加载: %s\n', restart_path);
    loaded = load(restart_path, 'state', 'config_signature');
    if ~strcmp(loaded.config_signature, config_signature)
        error('重启文件配置签名不匹配。');
    end
    state = loaded.state;
    pos = state.pos;
    vel = state.vel;
    rho = state.rho;
    p = state.p;
    drho_dt = state.drho_dt;
    force = state.force;
    force_prior = state.force_prior;
    colour = state.colour;
    t = state.t;
    step = state.step;
    fprintf('重启: t=%.6f, step=%d\n', t, step);
else
    fprintf('从初始条件开始。\n');
end

%% S5: 初始邻居搜索 + 密度求和 + 核梯度修正
[pair_i, pair_j, dx_ij, dy_ij, r_ij, W_ij, dW_ij] = feval(neighbor_mex_name, pos, n_fluid, n_total, h, Lx, Ly, 1, 1);
[rho, Vol, B] = feval(physics_mex_name, 'density_correction', ...
    pair_i, pair_j, dx_ij, dy_ij, r_ij, W_ij, dW_ij, ...
    mass, n_fluid, n_total, rho0, h, inv_sigma0);
p = p0 * (rho ./ rho0 - 1.0);

%% S6: 主循环（双层时间步进）
while t < t_end - 1e-12
    target_time = min(t + output_interval, t_end);

    while t < target_time - 1e-12
        step = step + 1;

        % 1. Density Summation (在对流步之前)
        [rho, Vol, B] = feval(physics_mex_name, 'density_correction', ...
            pair_i, pair_j, dx_ij, dy_ij, r_ij, W_ij, dW_ij, ...
            mass, n_fluid, n_total, rho0, h, inv_sigma0);
        p = p0 * (rho ./ rho0 - 1.0);

        % 2. 计算粘性力
        viscous_force = feval(physics_mex_name, 'viscous_force', ...
            pair_i, pair_j, dx_ij, dy_ij, r_ij, dW_ij, ...
            vel, Vol, B, mu, h, n_fluid, n_total, mass, wall_vel);

        % 3. Transport Velocity Correction (在对流步之前)
        pos = feval(physics_mex_name, 'transport_correction', ...
            pair_i, pair_j, dx_ij, dy_ij, r_ij, dW_ij, ...
            Vol, B, pos, h, n_fluid, n_total);

        % 4. 计算对流时间步
        Dt = sph_advection_timestep(vel, force, force_prior, mass, h, mu, rho0, U_bulk);
        Dt = min(Dt, target_time - t);

        % KH 不稳定性：无体积力
        force_prior = viscous_force;

        % 5. 第一次积分 (对流步)
        [rho, p, pos, force, drho_dt] = feval(physics_mex_name, 'integration_1st', ...
            pair_i, pair_j, dx_ij, dy_ij, r_ij, dW_ij, ...
            Vol, B, rho, mass, pos, vel, drho_dt, force_prior, Dt, ...
            n_fluid, n_total, rho0, p0, c_f, wall_vel);

        acc_fluid = (force_prior + force) ./ mass;
        vel = vel + acc_fluid * Dt;

        % 6. 声学松弛循环
        relaxation_time = 0.0;
        while relaxation_time < Dt - 1e-12
            dt = sph_acoustic_timestep(vel, c_f, h, Dt - relaxation_time);

            [rho, p, pos, force, drho_dt] = feval(physics_mex_name, 'integration_1st', ...
                pair_i, pair_j, dx_ij, dy_ij, r_ij, dW_ij, ...
                Vol, B, rho, mass, pos, vel, drho_dt, force_prior, dt, ...
                n_fluid, n_total, rho0, p0, c_f, wall_vel);

            acc_fluid = (force_prior + force) ./ mass;
            vel = vel + acc_fluid * dt;

            rho = rho + drho_dt * (dt / 2.0);

            [pos, wrapped_x] = sph_periodic_bc(pos, n_fluid, Lx, 0, 1);
            [pos, wrapped_y] = sph_periodic_bc(pos, n_fluid, Ly, 0, 2);
            if wrapped_x || wrapped_y
                [pair_i, pair_j, dx_ij, dy_ij, r_ij, W_ij, dW_ij] = feval(neighbor_mex_name, pos, n_fluid, n_total, h, Lx, Ly, 1, 1);
            end

            % 更新压力 (不重新计算密度)
            p = p0 * (rho ./ rho0 - 1.0);

            viscous_force = feval(physics_mex_name, 'viscous_force', ...
                pair_i, pair_j, dx_ij, dy_ij, r_ij, dW_ij, ...
                vel, Vol, B, mu, h, n_fluid, n_total, mass, wall_vel);
            force = viscous_force;

            [pos, drho_dt, ~] = feval(physics_mex_name, 'integration_2nd', ...
                pair_i, pair_j, dx_ij, dy_ij, r_ij, dW_ij, ...
                Vol, rho, pos, vel, dt, n_fluid, n_total, wall_vel);
            rho = rho + drho_dt * (dt / 2.0);

            [pos, wrapped_x] = sph_periodic_bc(pos, n_fluid, Lx, 0, 1);
            [pos, wrapped_y] = sph_periodic_bc(pos, n_fluid, Ly, 0, 2);
            if wrapped_x || wrapped_y
                [pair_i, pair_j, dx_ij, dy_ij, r_ij, W_ij, dW_ij] = feval(neighbor_mex_name, pos, n_fluid, n_total, h, Lx, Ly, 1, 1);
            end

            relaxation_time = relaxation_time + dt;
        end

        [pos, ~] = sph_periodic_bc(pos, n_fluid, Lx, 0, 1);
        [pos, ~] = sph_periodic_bc(pos, n_fluid, Ly, 0, 2);

        if mod(step, sort_interval) == 0 && step ~= 1
            [pos, vel, rho, mass, wall_vel, drho_dt, force_prior, force, p, Vol, B, colour] = sph_sort_particles( ...
                pos, vel, rho, mass, wall_vel, drho_dt, force_prior, force, p, Vol, B, colour, n_fluid, Lx, h);
        end
        [pair_i, pair_j, dx_ij, dy_ij, r_ij, W_ij, dW_ij] = feval(neighbor_mex_name, pos, n_fluid, n_total, h, Lx, Ly, 1, 1);

        t = t + Dt;

        if mod(step, 20) == 0
            vmax = max(vecnorm(vel, 2, 2));
            fprintf('step=%d, t=%.6f/%.6f, Dt=%.4e, pairs=%d, vmax=%.4f\n', ...
                step, t, t_end, Dt, numel(pair_i), vmax);
        end

        if mod(step, 100) == 0
            validate_kh_simulation(pos, vel, U_bulk, step);
        end
    end

    fprintf('输出点: t=%.6f, step=%d\n', t, step);
    state = struct( ...
        'pos', pos, ...
        'vel', vel, ...
        'rho', rho, ...
        'p', p, ...
        'drho_dt', drho_dt, ...
        'force', force, ...
        'force_prior', force_prior, ...
        'colour', colour, ...
        't', t, ...
        'step', step);
    save_restart(restart_path, config_signature, state);
end

%% S7: 后处理与可视化
fprintf('后处理...\n');

% 最终验证
validate_kh_simulation(pos, vel, U_bulk, step);

% 计算涡量场
vorticity = compute_vorticity_simple(pos, vel, h, n_total);

% 可视化
fig = figure('Color', 'w', 'Position', [120, 120, 1800, 600]);

subplot(1, 4, 1);
scatter(pos(:, 1), pos(:, 2), 9, vel(:, 1), 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title('u_x Velocity Field');
colormap(turbo);
colorbar;
caxis([-1, 1]);

subplot(1, 4, 2);
scatter(pos(:, 1), pos(:, 2), 9, vel(:, 2), 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title('u_y Velocity Field');
colormap(turbo);
colorbar;
caxis([-0.5, 0.5]);

subplot(1, 4, 3);
scatter(pos(:, 1), pos(:, 2), 9, colour, 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title('Colour (Passive Scalar)');
colormap(turbo);
colorbar;

subplot(1, 4, 4);
scatter(pos(:, 1), pos(:, 2), 9, vorticity, 'filled');
axis equal;
xlim([0, Lx]);
ylim([0, Ly]);
grid on;
xlabel('x');
ylabel('y');
title('Vorticity Field');
colormap(turbo);
colorbar;

saveas(fig, result_png);
fprintf('结果图已保存: %s\n', result_png);

% 输出统计信息
fprintf('\n=== 最终统计 ===\n');
fprintf('外层速度: u_upper=%.4f, u_lower=%.4f\n', ...
    mean(vel(pos(:,2) > 0.9, 1)), mean(vel(pos(:,2) < 0.1, 1)));
fprintf('内层速度: u_center=%.4f\n', mean(vel(abs(pos(:,2) - 0.5) < 0.05, 1)));
fprintf('最大速度: vmax=%.4f (阈值=%.4f)\n', max(vecnorm(vel, 2, 2)), 2.0 * U_bulk);
fprintf('剪切层速度: u_upper_shear=%.4f, u_lower_shear=%.4f\n', ...
    mean(vel(abs(pos(:,2) - 0.75) < 0.05, 1)), mean(vel(abs(pos(:,2) - 0.25) < 0.05, 1)));

%% Local Function: 验证检查
function validate_kh_simulation(pos, vel, U_bulk, step)
    % 1. 外层速度检查
    u_upper = mean(vel(pos(:,2) > 0.9, 1));
    u_lower = mean(vel(pos(:,2) < 0.1, 1));
    if u_upper < 0.2 || u_lower < 0.2
        warning('Step %d: 外层速度异常 (u_upper=%.3f, u_lower=%.3f)', step, u_upper, u_lower);
    end

    % 2. 内层速度检查
    u_center = mean(vel(abs(pos(:,2) - 0.5) < 0.05, 1));
    if u_center > -0.2 || u_center < -0.8
        warning('Step %d: 内层速度异常 (u_center=%.3f)', step, u_center);
    end

    % 3. 速度幅值检查（放宽阈值，允许涡卷形成）
    vmax = max(vecnorm(vel, 2, 2));
    if vmax > 5.0 * U_bulk
        error('Step %d: 数值爆炸 (vmax=%.3f > %.3f)', step, vmax, 5.0 * U_bulk);
    end

    % 4. 剪切层发展检查
    u_upper_shear = mean(vel(abs(pos(:,2) - 0.75) < 0.05, 1));
    u_lower_shear = mean(vel(abs(pos(:,2) - 0.25) < 0.05, 1));
    if abs(u_upper_shear) > 2.0 * U_bulk || abs(u_lower_shear) > 2.0 * U_bulk
        warning('Step %d: 剪切层速度异常', step);
    end
end

%% Local Function: 简化涡量计算
function omega = compute_vorticity_simple(pos, vel, h, n)
    % 简化版涡量计算：omega = dv/dx - du/dy
    % 使用 SPH 核梯度近似
    omega = zeros(n, 1);

    for i = 1:n
        dvdx = 0;
        dudy = 0;

        for j = 1:n
            if i == j
                continue;
            end

            dx = pos(i, 1) - pos(j, 1);
            dy = pos(i, 2) - pos(j, 2);
            r = sqrt(dx^2 + dy^2);

            if r < 2*h && r > 1e-12
                % Cubic spline kernel gradient
                q = r / h;
                if q < 1
                    dW = -3*q + 2.25*q^2;
                elseif q < 2
                    dW = -0.75*(2-q)^2;
                else
                    dW = 0;
                end
                dW = dW / (h * r);

                dvdx = dvdx + (vel(j, 2) - vel(i, 2)) * dx * dW;
                dudy = dudy + (vel(j, 1) - vel(i, 1)) * dy * dW;
            end
        end

        omega(i) = dvdx - dudy;
    end
end
