function p = build_p_decouple(dose)
% ======================================================================
% 由标定结果自动生成 —— 可直接替换 build_p_decouple.m
% 运行 ris3_ft1e0  第 1 名  case b06_c12_cma
% fitness=402.332  objective=402.332  可行=True
% 十个氧化量来自该 case 的乘子 x 基线; DV/DI 来自该运行的 overrides。
% 注意 p.DCr2O3 = p.DCr2O3O 与 p.DO0 = p.DSiO2 仍是绑定, 没有写死。
% ======================================================================
% 唯一的参数来源。main 和 run_ckpt 都调用它, 保证参数不漂移。
% 改物理参数只改这里。
 
p.dim   = 2;
p.nx    = 50;
p.ny    = 300;
 
p.dt          = 1e-5;
p.GBrecovert  = 0.8 * p.dt;
p.dx    = 1;
p.dy    = 1;
% p.t_end = 1e7;

p.num_ckpt = 50;
p.num_output = 10;

% 后处理出图开关 (postprocess_matfdm / postprocess_decouple / postprocess_onlyRIS / scan_dx_onlyRIS 共用)。
% false: 只落盘 fields_timeseries.mat 与 *_final.csv, 不画任何 png。true: 恢复全部图。
p.make_plots = false;

% ---- 缺陷场 ----
p.V_init = 1e-13;  p.V_DBC = 1e-13;
p.I_init = 1e-30;  p.I_DBC = 1e-30;

% GB 缺陷汇 (x=1 列) 的边界条件:
%   'robin'    : J_V·n = kgbV*(C_V - C_V^eq), J_I·n = kgbI*(C_I - C_I^eq), n 指向 GB;
%                C_eq 取 V_DBC / I_DBC。i=1 为半控制体, V/I 在 GB 上是活的。
%   'dirichlet': 旧行为, V(:,1)=V_DBC, I(:,1)=I_DBC 钉死。
p.gb_defect_bc = 'robin';


% 重置目标 = 热平衡浓度 (仅 handoff_reset_defects=true 时用到)。
% 取成与 Veq/Ieq 一致, 重置后 Ks*(Veq-V) 恒为 0。
p.def_floor_V = 1e-13;
p.def_floor_I = 1e-30;

% 辐照段结束交接到氧化段时, 缺陷场怎么处理:
%   false (默认) —— 保留辐照末态, 过饱和缺陷按 Ks 汇项以 1/Ks=1000 s 自然退火
%   true         —— 一次性重置到热平衡值 (def_floor_V / def_floor_I),
%                   相当于假定退火瞬间完成
% 两版结果分开存: true 时输出目录/checkpoint 变成 dose<x>_reset, 不覆盖默认版。
p.handoff_reset_defects = false;


p.kgbV = 30000;   p.kgbI = 200000;     
p.Ks = 0.0;
DCrV = 5e4;
DFeV = 3.5e4;
DNiV = 2.4e4;
DSiV = 5e4;
p.DV = [DCrV, DFeV, DNiV,DSiV];
DCrI = 3e5;
DFeI = 3e5;
DNiI = 3e5;
DSiI = 1.25e6;
p.DI = [DCrI,DFeI,DNiI,DSiI];
p.f0V = 0.78;
p.f0I = 0.44;
p.dose_rate   = 6e-6;
p.eff = 0.2;
p.dose = dose;
p.irr_time = p.dose/p.dose_rate;
p.oxi_time = 500*60*60;

% ← 扫描时由外部覆盖
p.recomb_rate = 1e4;
 
% ---- 金属 / O 初值与边界 ----
% 304NG 体相成分 (Deng 2017, wt%: Cr 19.51, Ni 8.87, Si 0.27, Mn 1.73, C 0.04, P 0.021,
% S 0.002, Co 0.04, Fe bal.) 换算成四元素位分数: C 为间隙原子不占格点, Mn/Co/P/S 并入 Fe。
% 原值 (0.2 / 0.7083 / 0.089 / 0.0027) 直接取的 wt%/100, Si 低了一倍。2026-11-03 改。
p.Cr_init = 0.2069;   p.Cr_DCB = 0.2069;
p.Fe_init = 0.7045;   p.Fe_DCB = 0.7045;
p.Ni_init = 0.0833;   p.Ni_DCB = 0.0833;
p.Si_init = 0.0053;   p.Si_DCB = 0.0053;
p.O_init  = 0.0;   p.O_DCB  = 1.0;
p.Cr2O3_init = 0.0;  p.Fe3O4_init = 0.0;
p.FeCr2O4_init = 0.0; p.SiO2_init = 0.0;

% ---- 穿膜输运 (nm^2/s; 1e-17 cm2/s = 1e-3 nm2/s) ----
p.DCr2O3O  = 4e-05;      % O 穿内层
p.DCr2O3 = p.DCr2O3O;  p.DFe3O4 = 5e-3;  p.DFeCr2O4 = 1e-05;  p.DSiO2 = 0.8;
% 氧化物局部 Deff(x) = (DCr2O3*L_Cr2O3 + DFe3O4*L_Fe3O4 + ...)/ΣL + DSiO2*(L_SiO2/ΣL)^m (oxide_Deff),
% SiO2 为 Archie 形式, m = 1 即纯并联。x 方向 Dx = L/∫dx/Deff, y 方向 Dy = ∫Deff dx/L (calc_DO)。
p.archie_m = 2;
 
% ---- 界面动力学 (nm/s) ----
p.kCr = 6e-4;  p.kSi = 7e-4;  p.kFe = 5e-5;  p.kspin = 0;   % 原 2e-5; spinel 关闭
% kspin = 0 => aSpin = 0 => qSpin = 0 (mu_closure 中 spinel 项线性, 零值安全);
% FeCr2O4 状态量保留, 恒为 0, 状态向量/JPattern/后处理不变。
 
% ---- 热力学门控 (无量纲; 默认全关) ----
p.E_Si = 0;  p.E_Cr = 0;  p.E_mag = 0.0;  p.E_spin = 0;
p.kRobin = 0.4;
% O场(水归一)与金属(site fraction)的原子当量换算: rOM = C_O,ref/Nden
% 满水通道 O 密度锚 ~33/87≈0.38; 稀载流子则 <<1。=1 完全还原旧行为。
p.rOM = 22/87;
% ---- 界面元素分配模式开关 (rhs_aks) ----
%   'aziz'   : 界面扫掠俘获 (Aziz 型, 用下面的 v_rearr), 不用 GB 快速扩散
%   'gbdiff' : GB 快速扩散 (用下面的 fGB / gb_mouth_C / kRobin_gb), 不用俘获
%   'both'   : 两者都开
p.interface_mode = 'aziz';
% ---- 界面扫掠与俘获 (rhs_aks 里的 rearrange 旋钮) ----
% 扫掠速率 s = max_i R_i^ox/c_i 由氧化需求反推 (通常 = R_Cr/c_Cr, 早期 ~1e-2 nm/s,
% 扩散限制后随 Jr 一起下降); 未氧化的扫入金属 (Fe/Ni) 按 λ = s/(s+v_rearr) 被俘获消耗。
% 每个元素单独一个 rearrange 速度, 顺序 [Cr Fe Ni Si] (与 rhs_aks 里 c_int/R_ox 的列序一致):
%   λ_i = s/(s + v_rearr_i)。某元素 = Inf 即该元素不俘获 (旧行为); = 0 即该元素全俘获。
% 标量仍兼容 (rhs_aks 会展开成四个相同值)。待标定。
% p.v_rearr = [1e-12, 1e-12, 2e-6, 1e-12];   % nm/s, [Cr Fe Ni Si]
% % 扫掠速率 s 的定义: 'max'        = max_i R_i^ox/c_i (只看氧化需求, 旧定义)
% %                    'consistent' = 迭代到与最终总消耗 (氧化 + 俘获) 定义的界面速度一致,
% %                                   s*C = Σ_i [R_i + λ_i(s)*(s*c_i - R_i)_+], 根在 [ΣR/C, max R/c] 内
% p.aziz_sweep = 'consistent';
p.v_rearr = [1e-7, 1e-7, 1.5e-5, 1e-7];   % nm/s, [Cr Fe Ni Si]
% 扫掠速率 s 的定义: 'max'        = max_i R_i^ox/c_i (只看氧化需求, 旧定义)
%                    'consistent' = 迭代到与最终总消耗 (氧化 + 俘获) 定义的界面速度一致,
%                                   s*C = Σ_i [R_i + λ_i(s)*(s*c_i - R_i)_+], 根在 [ΣR/C, max R/c] 内
p.aziz_sweep = 'max';
% ---- 沿 GB 的金属扩散加速 (rhs_aks 里的 fGB 旋钮) ----
% 氧化段 GB 列 i=1 上各元素沿 y 以 D_i^GB = fGB*D_iV*V_DBC (热平衡 V) 扩散, 散度进 J_r 与晶格速度。
% 辐照段由 run_ckpt_decouple 强制 fGB=0。=0 即关闭。待标定。
% 上端口部: Robin kRobin_gb/(sqrt(t)+10)*(gb_mouth_C - C), 外侧 = 水;
% 下端 j=ny = 实时远场 (Dirichlet 取 (ny,1) 当前值, 不受 GB 扩散影响)。
p.fGB = 3e8;
p.gb_mouth_C = [0, 0, 0, 0];   % [Cr Fe Ni Si], 口部外侧金属浓度
p.kRobin_gb = 0.05 * p.kRobin;  % 金属口部溶出系数, 比 O 的 kRobin 小一个量级

% ---- 侧向闭合 (gb_channel_closure_derivation.pdf) ----
%   'laplace': 整个氧化物截面为 O 通道, 半宽 L = max(slab, ΣL_k) (模型域是镜像一半,
%              空 GB 全宽 2*slab); 沿 GB 电导 D_eff*L, 储存 d(L*C̄)/dt (含稀释),
%              界面通量由 Laplace 基模本征值 mu 给出 (solve_mu / mu_closure)。
%   'node'   : 旧模型, 固定 slab 通道 + 膜电导 D/(ΣL_k+Lmin) 闭合 (solve_node)。
% 两者的输出目录与 checkpoint 分开 (run_ckpt_decouple 按 closure 打 tag)。
p.closure = 'laplace';
p.tolMu   = 1e-10;      % mu 迭代的相对收敛容差 (|g| <= tolMu*(D mu^2 C/L + Q))

% ---- 数值 ----
p.Lmin = 0.3;  p.epsP = 1e-5;  p.epsC = 1e-12;  p.tolNode = 1e-12;   % Lmin/tolNode 仅 'node' 用
p.kdiss = 0;

% ---- 求解器数值参数 (全部可调, run_ckpt_decouple 读这些字段建 odeset) ----
p.rtol       = 1e-4;    % ode15s RelTol

% AbsTol。缺陷场 V/I 共用 atol_def —— 这是沿用的折中设定, 细节与"为什么不
% 按地板收紧"的实测结论写在 run_ckpt_decouple.m 的 build_abstol 里。
p.atol_def   = 1e-13;   % V, I
p.atol_metal = 1e-7;    % Cr, Fe, Ni, Si
p.atol_O     = 1e-6;    % O
p.atol_oxide = 1e-5;    % 4 种氧化物

% NonNegative 作用域。true = 1:M (原行为, 缺陷场也约束)。
% 置 false 需同时收紧 atol_def, 否则 V/I 会自由变负。
p.nonneg_defects = true;

% log() 的下限, 只为挡住 log(0)=-Inf / log(负)=复数, 必须【远低于任何物理值】。
% 教训: 曾把介质地板取成 p.V_init, 而 V_DBC 恰好也等于它, 结果紧邻边界那个面
% 两侧被钳成同值, dlogV 恒为 0, 把边界回流的恢复通量整个抹掉, V 在 i=2 列被
% 钉死在 0 -> 步长塌到 6e-7 s。地板绝不能落在任何实际会取到的值附近。
p.logfloor_C = 1e-12;    % 金属浓度 (实际量级 1e-3~0.7); 介质 V/I 不再进 log

% (D) 最大步长, 秒。不设时 ode15s 用 hmax = 0.1*(窗长) (odearguments.m:166),
% 于是求解行为会随 num_ckpt 变化 —— 这正是"改 checkpoint 数量就好转"的第二条
% 耦合通道。设成一个【小于最短窗长】的绝对值, 求解行为就与 num_ckpt 解耦。
% 参考: oxi_time=1.8e6 s, num_ckpt=200 -> 窗长 9000 s; num_ckpt=50 -> 36000 s。
p.max_step   = 9000;

% ---- 物性 ----
p.slab = 0.05;  p.DO0 = p.DSiO2;  p.DOmax = 10;  p.alpha = 2.0;  p.oxide_character = 0.08;
p.NA = 6.02e23;  p.Nden = 87;
p.Cr2O3den   = 5.22e-21;  p.Cr2O3mass   = 151.99;
p.Fe3O4den   = 5.17e-21;  p.Fe3O4mass   = 231.53;
p.FeCr2O4den = 5.05e-21;  p.FeCr2O4mass = 223.83;
p.SiO2den    = 2.2e-21;   p.SiO2mass    = 60.08;
p.solver = 1;
end