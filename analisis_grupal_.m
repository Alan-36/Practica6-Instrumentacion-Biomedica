%% ========================================================================
%  PRÁCTICA ESPECIAL: Caracterización Metrológica de Latencia Digital y
%  Concordancia Temporal en Fotopletismografía (MAX30102 vs. Biopac)
%  Procesamiento Automático Grupal (N = 6 Voluntarios | REG1 vs. REG2)
% =========================================================================
clear; clc; close all;

%% 1. Configuración General y Parámetros de Procesamiento
iniciales   = 'AARC';
num_sujetos = 6;
fs          = 1000;                  % Frecuencia de muestreo común (Hz)

% Parámetros Welch (Sección 5.A: ventana Hanning 4 s, 50% traslape)
N_win_welch  = 4 * fs;
N_ovlp_welch = N_win_welch / 2;
N_fft_welch  = N_win_welch;
win_hann     = hanning(N_win_welch);

% Filtros Butterworth de 4.º orden (Sección 5.C)
[z_ppg, p_ppg, k_ppg] = butter(4, [0.5 15] / (fs/2), 'bandpass');
[sos_ppg, g_ppg]      = zp2sos(z_ppg, p_ppg, k_ppg);

[z_ecg, p_ecg, k_ecg] = butter(4, [0.5 35] / (fs/2), 'bandpass');
[sos_ecg, g_ecg]      = zp2sos(z_ecg, p_ecg, k_ecg);

[z_qrs, p_qrs, k_qrs] = butter(3, [5 22] / (fs/2), 'bandpass');
[sos_qrs, g_qrs]      = zp2sos(z_qrs, p_qrs, k_qrs);

% Estructuras para almacenar métricas individuales y latidos agrupados (N = 6)
filas_ind = struct([]);
idx_fila  = 0;

pool_PAT_bio_R1   = []; pool_PAT_crudo_R1 = []; pool_PAT_comp_R1 = [];
pool_PAT_bio_R2   = []; pool_PAT_crudo_R2 = []; pool_PAT_comp_R2 = [];

fprintf('=========================================================================\n');
fprintf(' INICIANDO PROCESAMIENTO GRUPAL AUTOMÁTICO (N = %d SUJETOS | 12 REGISTROS)\n', num_sujetos);
fprintf('=========================================================================\n');

%% 2. Bucle Principal sobre los 6 Sujetos y 2 Registros (REG1 y REG2)
for s = 1:num_sujetos
    for r = 1:2
        archivo_bio = sprintf('P%d_%s_SUJ%dY.txt', r, iniciales, s);
        archivo_max = sprintf('P%d_%s_SUJ%dY.csv', r, iniciales, s);

        if ~isfile(archivo_bio) || ~isfile(archivo_max)
            error('No se encontró %s o %s en la carpeta actual.', archivo_bio, archivo_max);
        end

        %% A. Carga Automática de Datos Crudos (Detección Robusta de Tiempo y Trigger)
        datos_bio = readmatrix(archivo_bio);

        % 1) Eliminar columnas vacías por tabulaciones finales y filas de encabezado
        datos_bio(:, mean(isnan(datos_bio), 1) > 0.5) = [];
        datos_bio = rmmissing(datos_bio);

        if isempty(datos_bio) || size(datos_bio, 2) < 3
            error('No se pudieron leer las columnas válidas en %s.', archivo_bio);
        end

        % 2) Reconstruir eje de tiempo en segundos (detectando si existe columna de tiempo)
        t_col = datos_bio(:, 1);
        if all(diff(t_col) > 0)
            dt_med = median(diff(t_col));
            if dt_med > 0.5                  % Tiempo en milisegundos (dt ~ 1 ms)
                t_bio_raw = (t_col - t_col(1)) / 1000;
            elseif dt_med < 1e-4             % Tiempo en minutos (dt ~ 1.667e-5 min)
                t_bio_raw = (t_col - t_col(1)) * 60;
            else                             % Tiempo ya en segundos (dt ~ 0.001 s)
                t_bio_raw = t_col - t_col(1);
            end
            cols_sig = datos_bio(:, 2:end);
        else
            t_bio_raw = (0 : size(datos_bio, 1)-1)' / fs;
            cols_sig  = datos_bio;
        end

        % 3) Descartar canales desconectados / planos
        activas_mask = std(cols_sig, 0, 1) > 1e-4;
        cols_sig     = cols_sig(:, activas_mask);
        n_cols       = size(cols_sig, 2);

        % 4) Detectar columna Trigger: pulso digital alto (>80%) durante >50% del registro
        idx_trig = [];
        for c = 1:n_cols
            col       = cols_sig(:, c);
            col_norm  = (col - min(col)) / (max(col) - min(col) + eps);
            prop_alto = mean(col_norm > 0.80);
            en_rieles = mean((col_norm > 0.80) | (col_norm < 0.20));
            if (prop_alto > 0.50) && (en_rieles > 0.90)
                idx_trig = c;
                break;
            end
        end

        if isempty(idx_trig)
            error('No se detectó el canal Trigger activo en %s.', archivo_bio);
        end

        % 5) Separar ECG y PPG en los dos canales fisiológicos restantes por energía QRS (10-35 Hz)
        cand_bio = setdiff(1:n_cols, idx_trig);
        c1 = detrend(cols_sig(:, cand_bio(1)));
        c2 = detrend(cols_sig(:, cand_bio(2)));

        hf_ratio_1 = bandpower(c1, fs, [10 35]) / bandpower(c1, fs, [0.5 35]);
        hf_ratio_2 = bandpower(c2, fs, [10 35]) / bandpower(c2, fs, [0.5 35]);

        if hf_ratio_1 >= hf_ratio_2
            idx_ecg = cand_bio(1);
            idx_ppg = cand_bio(2);
        else
            idx_ecg = cand_bio(2);
            idx_ppg = cand_bio(1);
        end

        ecg_raw  = cols_sig(:, idx_ecg);
        ppg_bio  = cols_sig(:, idx_ppg);
        trig_bio = cols_sig(:, idx_trig);

        % MAX30102 (.csv): 1 línea de encabezado -> [Tiempo_us, Trigger, PPG_IR, PPG_RED]
        datos_max = readmatrix(archivo_max, 'NumHeaderLines', 1);
        datos_max(:, mean(isnan(datos_max), 1) > 0.5) = [];
        datos_max = rmmissing(datos_max);

        t_max_raw = (datos_max(:, 1) - datos_max(1, 1)) / 1e6;
        trig_max  = datos_max(:, 2);
        ppg_max   = datos_max(:, 3);       % Canal IR 880 nm

        dc_max_cuentas = mean(ppg_max);
        dc_max_pct     = (dc_max_cuentas / (2^18)) * 100;
        %% B. Sincronización por Flancos de Trigger y Remuestreo Spline a 1000 Hz
        umb_bio = (max(trig_bio) + min(trig_bio)) / 2;
        act_bio = find(trig_bio > umb_bio);
        if ~isempty(act_bio)
            i_ini_b  = act_bio(1);
            i_fin_b  = act_bio(end);
            t_bio_tr = t_bio_raw(i_ini_b:i_fin_b) - t_bio_raw(i_ini_b);
            ecg_tr   = ecg_raw(i_ini_b:i_fin_b);
            ppg_b_tr = ppg_bio(i_ini_b:i_fin_b);
        else
            t_bio_tr = t_bio_raw - t_bio_raw(1);
            ecg_tr   = ecg_raw;
            ppg_b_tr = ppg_bio;
        end

        if max(trig_max) > min(trig_max)
            umb_max  = (max(trig_max) + min(trig_max)) / 2;
            act_max  = find(trig_max > umb_max);
            i_ini_m  = act_max(1);
            i_fin_m  = act_max(end);
            t_max_tr = t_max_raw(i_ini_m:i_fin_m) - t_max_raw(i_ini_m);
            ppg_m_tr = ppg_max(i_ini_m:i_fin_m);
        else
            t_max_tr = t_max_raw;
            ppg_m_tr = ppg_max;
        end

        % Eliminar marcas de tiempo duplicadas si existieran antes de spline
        [t_max_u, idx_u] = unique(t_max_tr, 'stable');
        ppg_m_u          = ppg_m_tr(idx_u);

        dur_comun = min(t_bio_tr(end), t_max_u(end));
        t_sync    = (0 : 1/fs : dur_comun)';

        ecg_sync     = interp1(t_bio_tr, ecg_tr,   t_sync, 'linear', 'extrap');
        ppg_bio_sync = interp1(t_bio_tr, ppg_b_tr, t_sync, 'linear', 'extrap');
        ppg_max_sync = interp1(t_max_u,  ppg_m_u,  t_sync, 'spline');

        %% C. Control de Calidad de Señal (SNR mediante PSD de Welch)
        ecg_sin_dc     = detrend(ecg_sync);
        ppg_bio_sin_dc = detrend(ppg_bio_sync);
        ppg_max_sin_dc = detrend(ppg_max_sync);

        [Pxx_ecg, f]     = pwelch(ecg_sin_dc,     win_hann, N_ovlp_welch, N_fft_welch, fs);
        [Pxx_ppg_bio, ~] = pwelch(ppg_bio_sin_dc, win_hann, N_ovlp_welch, N_fft_welch, fs);
        [Pxx_ppg_max, ~] = pwelch(ppg_max_sin_dc, win_hann, N_ovlp_welch, N_fft_welch, fs);

        SNR_ecg_dB     = 10 * log10(bandpower(Pxx_ecg, f, [0.5 35], 'psd') / ...
                                    bandpower(Pxx_ecg, f, [40 100], 'psd'));
        SNR_ppg_bio_dB = 10 * log10(bandpower(Pxx_ppg_bio, f, [0.5 12], 'psd') / ...
                                    bandpower(Pxx_ppg_bio, f, [15 35], 'psd'));
        SNR_ppg_max_dB = 10 * log10(bandpower(Pxx_ppg_max, f, [0.5 12], 'psd') / ...
                                    bandpower(Pxx_ppg_max, f, [15 35], 'psd'));

        %% D. Filtrado de Fase Cero (filtfilt) y Alineación de Polaridad
        ppg_bio_filt = filtfilt(sos_ppg, g_ppg, ppg_bio_sin_dc);
        ppg_max_filt = filtfilt(sos_ppg, g_ppg, ppg_max_sin_dc);

        if corr(ppg_max_filt, ppg_bio_filt) < 0
            ppg_max_filt = -ppg_max_filt;
        end

        %% E. Primera Derivada Temporal Normalizada (dPPG/dt)
        dPPG_Biopac = gradient(ppg_bio_filt, 1/fs);
        dPPG_Biopac = dPPG_Biopac / std(dPPG_Biopac);

        dPPG_MAX    = gradient(ppg_max_filt, 1/fs);
        dPPG_MAX    = dPPG_MAX / std(dPPG_MAX);

        %% F. Latencia (tau_media) y Jitter (sigma_tau) en 12 Ventanas de 10 s
        N_win_10s    = 10 * fs;
        num_ventanas = min(12, floor((length(t_sync) + 10) / N_win_10s));
        tau_k        = nan(num_ventanas, 1);
        corr_max_k   = nan(num_ventanas, 1);

        for k = 1:num_ventanas
            idx_ini = (k - 1) * N_win_10s + 1;
            idx_fin = min(k * N_win_10s, length(t_sync));

            seg_max = dPPG_MAX(idx_ini:idx_fin);
            seg_bio = dPPG_Biopac(idx_ini:idx_fin);

            [R_xy, lags] = xcorr(seg_max, seg_bio, 'normalized');
            mascara_lag  = (lags >= -round(0.06 * fs)) & (lags <= round(0.06 * fs));
            R_sub        = R_xy(mascara_lag);
            lags_sub     = lags(mascara_lag);

            [corr_max_k(k), idx_pico] = max(R_sub);
            tau_k(k)                  = lags_sub(idx_pico) / fs;
        end

        corr_media   = mean(corr_max_k, 'omitnan');
        tau_latencia = mean(tau_k, 'omitnan');
        sigma_tau    = std(tau_k, 'omitnan');

        %% G. Detección Robusta de Complejos QRS y Cálculo de PAT Latido a Latido
        ecg_filt    = filtfilt(sos_ecg, g_ecg, ecg_sin_dc);
        ecg_qrs     = filtfilt(sos_qrs, g_qrs, ecg_sin_dc);
        energia_qrs = movmean([0; diff(ecg_qrs)].^2, round(0.06 * fs));

        n_bloques  = floor(length(energia_qrs) / (2 * fs));
        max_bloque = max(reshape(energia_qrs(1:n_bloques*2*fs), 2*fs, n_bloques), [], 1);
        umbral_qrs = 0.30 * median(max_bloque);

        [~, locs_qrs] = findpeaks(energia_qrs, ...
            'MinPeakDistance', round(0.42 * fs), ...
            'MinPeakHeight', umbral_qrs);

        locs_R  = nan(size(locs_qrs));
        radio_r = round(0.045 * fs);
        for m = 1:length(locs_qrs)
            i1 = max(1, locs_qrs(m) - radio_r);
            i2 = min(length(ecg_filt), locs_qrs(m) + radio_r);
            [~, idx_local] = max(abs(ecg_filt(i1:i2)));
            locs_R(m) = i1 + idx_local - 1;
        end
        locs_R = unique(locs_R);

        PAT_Biopac    = [];
        PAT_MAX_crudo = [];
        win_min       = round(0.10 * fs);
        win_max       = round(0.45 * fs);

        for n = 1:length(locs_R)
            idx_R = locs_R(n);
            if (idx_R + win_max) <= length(t_sync)
                rango = (idx_R + win_min) : (idx_R + win_max);
                [~, pos_bio] = max(dPPG_Biopac(rango));
                [~, pos_max] = max(dPPG_MAX(rango));

                t_R_n       = t_sync(idx_R);
                t_pie_bio_n = t_sync(rango(pos_bio));
                t_pie_max_n = t_sync(rango(pos_max));

                PAT_Biopac(end+1, 1)    = t_pie_bio_n - t_R_n;
                PAT_MAX_crudo(end+1, 1) = t_pie_max_n - t_R_n;
            end
        end

        PAT_MAX_comp = PAT_MAX_crudo - tau_latencia;
        dPAT_crudo   = PAT_MAX_crudo - PAT_Biopac;
        dPAT_comp    = PAT_MAX_comp  - PAT_Biopac;

        % Acumular latidos para análisis de concordancia Bland-Altman global
        if r == 1
            pool_PAT_bio_R1   = [pool_PAT_bio_R1;   PAT_Biopac * 1000];
            pool_PAT_crudo_R1 = [pool_PAT_crudo_R1; PAT_MAX_crudo * 1000];
            pool_PAT_comp_R1  = [pool_PAT_comp_R1;  PAT_MAX_comp * 1000];
        else
            pool_PAT_bio_R2   = [pool_PAT_bio_R2;   PAT_Biopac * 1000];
            pool_PAT_crudo_R2 = [pool_PAT_crudo_R2; PAT_MAX_crudo * 1000];
            pool_PAT_comp_R2  = [pool_PAT_comp_R2;  PAT_MAX_comp * 1000];
        end

        %% H. Guardar Métricas del Registro
        idx_fila = idx_fila + 1;
        filas_ind(idx_fila).Sujeto           = string(sprintf('SUJ%02d', s));
        filas_ind(idx_fila).Registro         = string(sprintf('REG%d', r));
        filas_ind(idx_fila).DC_MAX_pct       = round(dc_max_pct, 1);
        filas_ind(idx_fila).SNR_ECG_dB       = round(SNR_ecg_dB, 2);
        filas_ind(idx_fila).SNR_PPG_Bio_dB   = round(SNR_ppg_bio_dB, 2);
        filas_ind(idx_fila).SNR_PPG_MAX_dB   = round(SNR_ppg_max_dB, 2);
        filas_ind(idx_fila).Corr_Cruzada     = round(corr_media, 3);
        filas_ind(idx_fila).Tau_ms           = round(tau_latencia * 1000, 2);
        filas_ind(idx_fila).Jitter_ms        = round(sigma_tau * 1000, 2);
        filas_ind(idx_fila).Latidos          = length(PAT_Biopac);
        filas_ind(idx_fila).PAT_Bio_ms       = round(mean(PAT_Biopac) * 1000, 2);
        filas_ind(idx_fila).PAT_Bio_DE_ms    = round(std(PAT_Biopac) * 1000, 2);
        filas_ind(idx_fila).PAT_MAX_Crudo_ms = round(mean(PAT_MAX_crudo) * 1000, 2);
        filas_ind(idx_fila).PAT_MAX_Comp_ms  = round(mean(PAT_MAX_comp) * 1000, 2);
        filas_ind(idx_fila).PAT_MAX_DE_ms    = round(std(PAT_MAX_comp) * 1000, 2);
        filas_ind(idx_fila).Err_Crudo_ms     = round(mean(dPAT_crudo) * 1000, 2);
        filas_ind(idx_fila).Err_Comp_ms      = round(mean(dPAT_comp) * 1000, 2);
        filas_ind(idx_fila).Err_Comp_DE_ms   = round(std(dPAT_comp) * 1000, 2);

        fprintf('[OK] %s - %s | SNR_ECG: %.1f dB | SNR_Bio: %.1f dB | SNR_MAX: %.1f dB | Corr: %.3f | tau: %.2f ms | Jitter: %.2f ms | Err_Comp: %+.2f +/- %.2f ms\n', ...
            filas_ind(idx_fila).Sujeto, filas_ind(idx_fila).Registro, ...
            SNR_ecg_dB, SNR_ppg_bio_dB, SNR_ppg_max_dB, corr_media, ...
            tau_latencia*1000, sigma_tau*1000, mean(dPAT_comp)*1000, std(dPAT_comp)*1000);
    end
end

T_ind = struct2table(filas_ind);
T_R1  = T_ind(strcmp(T_ind.Registro, 'REG1'), :);
T_R2  = T_ind(strcmp(T_ind.Registro, 'REG2'), :);

%% 3. Despliegue de Tablas Individuales Divididas para Lectura Limpia (IEEE)
fprintf('\n=========================================================================\n');
fprintf(' TABLA 1A (IEEE): CALIDAD DE SEÑAL (SNR) Y LATENCIA POR SUJETO (N = 6)\n');
fprintf('=========================================================================\n');
disp(T_ind(:, {'Sujeto','Registro','DC_MAX_pct','SNR_ECG_dB','SNR_PPG_Bio_dB', ...
               'SNR_PPG_MAX_dB','Corr_Cruzada','Tau_ms','Jitter_ms'}));

fprintf('\n=========================================================================\n');
fprintf(' TABLA 1B (IEEE): CONCORDANCIA DE PAT PRE Y POST-COMPENSACIÓN (N = 6)\n');
fprintf('=========================================================================\n');
disp(T_ind(:, {'Sujeto','Registro','Latidos','PAT_Bio_ms','PAT_Bio_DE_ms', ...
               'PAT_MAX_Crudo_ms','PAT_MAX_Comp_ms','Err_Crudo_ms','Err_Comp_ms','Err_Comp_DE_ms'}));

%% 4. Tabla Estadística Grupal (N = 6) y Contraste Pareado REG1 vs. REG2
metricas_num = {'SNR_ECG_dB','SNR_PPG_Bio_dB','SNR_PPG_MAX_dB','Corr_Cruzada', ...
                'Tau_ms','Jitter_ms','PAT_Bio_ms','PAT_MAX_Crudo_ms', ...
                'PAT_MAX_Comp_ms','Err_Crudo_ms','Err_Comp_ms','Err_Comp_DE_ms'};

n_m      = length(metricas_num);
R1_Media = zeros(n_m, 1); R1_DE = zeros(n_m, 1);
R2_Media = zeros(n_m, 1); R2_DE = zeros(n_m, 1);
p_valor  = zeros(n_m, 1);

for i = 1:n_m
    v1 = T_R1.(metricas_num{i});
    v2 = T_R2.(metricas_num{i});

    R1_Media(i) = round(mean(v1), 2);
    R1_DE(i)    = round(std(v1), 2);
    R2_Media(i) = round(mean(v2), 2);
    R2_DE(i)    = round(std(v2), 2);

    % Prueba t pareada bilateral (sin depender de toolboxes externos)
    dif  = v1 - v2;
    df   = num_sujetos - 1;
    t_st = mean(dif) / (std(dif) / sqrt(num_sujetos));
    p_valor(i) = round(betainc(df / (df + t_st^2), df/2, 0.5), 4);
end

T_grupal = table(R1_Media, R1_DE, R2_Media, R2_DE, p_valor, 'RowNames', metricas_num);

fprintf('\n=========================================================================\n');
fprintf(' TABLA 2 (IEEE): RESUMEN GRUPAL (N = 6) Y CONTRASTE REG1 vs. REG2\n');
fprintf('=========================================================================\n');
disp(T_grupal);

%% 5. Exportar Tablas a Excel para Redacción Directa en Artículo IEEE
archivo_xlsx = 'Resultados_Consolidados_Practica6_N6.xlsx';
writetable(T_ind,    archivo_xlsx, 'Sheet', 'Todos_Registros_12');
writetable(T_R1,     archivo_xlsx, 'Sheet', 'Grupo_REG1_Original');
writetable(T_R2,     archivo_xlsx, 'Sheet', 'Grupo_REG2_Intercambiado');
writetable(T_grupal, archivo_xlsx, 'Sheet', 'Comparativa_Grupal_IEEE', 'WriteRowNames', true);
fprintf('Archivo Excel generado: %s\n', archivo_xlsx);

%% 6. Gráficas de Concordancia Bland-Altman y Estabilidad REG1 vs. REG2 (300 dpi)
% --- Figura 1: Bland-Altman Global (Todos los latidos de los 6 sujetos) ---
PAT_bio_all   = [pool_PAT_bio_R1;   pool_PAT_bio_R2];
PAT_crudo_all = [pool_PAT_crudo_R1; pool_PAT_crudo_R2];
PAT_comp_all  = [pool_PAT_comp_R1;  pool_PAT_comp_R2];

fig1 = figure('Name', 'Bland-Altman Global N=6', 'Color', 'w', 'Position', [100 100 1050 430]);

% Panel A: Sin compensar
subplot(1, 2, 1);
prom_pre = 0.5 * (PAT_bio_all + PAT_crudo_all);
dif_pre  = PAT_crudo_all - PAT_bio_all;
sesgo_pre = mean(dif_pre);
loa_pre   = 1.96 * std(dif_pre);

scatter(prom_pre, dif_pre, 10, [0.75 0.22 0.17], 'filled', 'MarkerFaceAlpha', 0.35); hold on;
yline(sesgo_pre, 'k-',  'LineWidth', 1.5);
yline(sesgo_pre + loa_pre, 'k--', 'LineWidth', 1.2);
yline(sesgo_pre - loa_pre, 'k--', 'LineWidth', 1.2);
yline(0, 'b:', 'LineWidth', 1.0);
title(sprintf('(a) PAT Sin Compensar (n = %d latidos)', length(dif_pre)));
xlabel('Media (PAT_{MAX,crudo} + PAT_{Biopac}) / 2  [ms]');
ylabel('Diferencia PAT_{MAX,crudo} - PAT_{Biopac}  [ms]');
legend({'Latidos (N=6)', sprintf('Sesgo: %.2f ms', sesgo_pre), ...
        sprintf('LoA 95%%: [%.1f, %.1f] ms', sesgo_pre-loa_pre, sesgo_pre+loa_pre)}, ...
       'Location', 'southwest');
ylim([-110 80]); grid on;

% Panel B: Compensado
subplot(1, 2, 2);
prom_pos  = 0.5 * (PAT_bio_all + PAT_comp_all);
dif_pos   = PAT_comp_all - PAT_bio_all;
sesgo_pos = mean(dif_pos);
loa_pos   = 1.96 * std(dif_pos);

scatter(prom_pos, dif_pos, 10, [0.11 0.45 0.68], 'filled', 'MarkerFaceAlpha', 0.35); hold on;
yline(sesgo_pos, 'k-',  'LineWidth', 1.5);
yline(sesgo_pos + loa_pos, 'k--', 'LineWidth', 1.2);
yline(sesgo_pos - loa_pos, 'k--', 'LineWidth', 1.2);
yline(0, 'r:', 'LineWidth', 1.0);
title(sprintf('(b) PAT Compensado con \\tau_{media} (n = %d latidos)', length(dif_pos)));
xlabel('Media (PAT_{MAX,comp} + PAT_{Biopac}) / 2  [ms]');
ylabel('Diferencia PAT_{MAX,comp} - PAT_{Biopac}  [ms]');
legend({'Latidos (N=6)', sprintf('Sesgo: %.2f ms', sesgo_pos), ...
        sprintf('LoA 95%%: [%.1f, %.1f] ms', sesgo_pos-loa_pos, sesgo_pos+loa_pos)}, ...
       'Location', 'southwest');
ylim([-110 80]); grid on;

exportgraphics(fig1, 'Figura1_BlandAltman_N6.png', 'Resolution', 300);

% --- Figura 2: Comparación Pareada REG1 vs. REG2 por Sujeto ---
fig2 = figure('Name', 'Comparacion REG1 vs REG2', 'Color', 'w', 'Position', [150 150 980 400]);

subplot(1, 2, 1);
plot([1 2], [T_R1.Tau_ms, T_R2.Tau_ms]', '-o', 'LineWidth', 1.4, 'MarkerSize', 6);
xlim([0.7 2.3]); xticks([1 2]); xticklabels({'REG1 (Original)', 'REG2 (Intercambiado)'});
ylabel('Latencia Determinista \tau_{media} [ms]');
title('(a) Estabilidad de \tau_{media} entre Dedos (N = 6)');
legend({'SUJ01','SUJ02','SUJ03','SUJ04','SUJ05','SUJ06'}, 'Location', 'best');
grid on;

subplot(1, 2, 2);
bar_data = [T_R1.Jitter_ms, T_R2.Jitter_ms];
bar(bar_data);
xticklabels({'SUJ01','SUJ02','SUJ03','SUJ04','SUJ05','SUJ06'});
ylabel('Jitter Temporal \sigma_\tau [ms]');
title('(b) Dispersión Temporal (\sigma_\tau) por Voluntario');
legend({'REG1 (Original)', 'REG2 (Intercambiado)'}, 'Location', 'northwest');
grid on;

exportgraphics(fig2, 'Figura2_Latencia_Jitter_REG1_REG2.png', 'Resolution', 300);
fprintf('Figuras guardadas a 300 dpi: Figura1_BlandAltman_N6.png y Figura2_Latencia_Jitter_REG1_REG2.png\n');