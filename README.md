# Practica6-Instrumentacion-Biomedica
Caracterización metrológica de latencia digital MAX30102 vs Biopac SS4LA (N=6).
# Caracterización Metrológica de Latencia Digital y Concordancia Temporal en Fotopletismografía (MAX30102 vs. Biopac SS4LA)

* **Autor:** Alan Antonio Romero Cruz (`AARC`)
* **Experiencia Educativa:** Instrumentación Biomédica
* **Cohorte:** $N = 6$ voluntarios sanos ($3\text{ H} / 3\text{ M}$), $12$ registros de $120\text{ s}$ ($n = 1,971$ latidos válidos)

## Configuración Experimental
* **Sistema de Referencia (Biopac):** $f_s = 1000\text{ Hz}$ — CH1: ECG Derivación I (`0.5–35 Hz`), CH2: PPG SS4LA (`0.5–35 Hz`), CH3: Pulso digital *Trigger* en acoplamiento DC.
* **Sistema Digital (MAX30102):** Modo $\text{SpO}_2$ (IR $880\text{ nm}$), `SPO2_SR = 400 Hz`, `SAMPLE_AVG = 1`, `LED_PW = 411 µs` ($18\text{ bits}$), `LED2_PA = 8.4 mA` y lectura por interrupción física `INT`.

## Estructura del Repositorio
* `Bitacora_Sujetos.csv`: Bitácora antropométrica y parámetros de calibración LED de los 6 voluntarios.
* `P1_AARC_SUJ01_REG1` a `P1_AARC_SUJ06_REG2` (`.csv`, `.acq`, `.txt`): Registros crudos sincronizados en configuración base (`REG1`) y con intercambio de dedos (`REG2`).
* `Firmware_MAX30102_P1_v2.ino` y `guardardatos.m`: Código de adquisición por interrupción hardware y captura serial.
* `Proc_prac6.m` y `analisis_grupal.m`: Scripts de procesamiento espectral (SNR), correlación cruzada ($d\text{PPG}/dt$) y compensación metrológica de PAT.
* `Reporte_IEEE_Practica6_AARC.pdf`: Artículo técnico en formato IEEE a doble columna con resultados y análisis estadístico.
