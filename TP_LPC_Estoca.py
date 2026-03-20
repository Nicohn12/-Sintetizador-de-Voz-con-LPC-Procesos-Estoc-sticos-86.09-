import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as signal
from scipy.linalg import toeplitz
import scipy.io.wavfile as wav
import os
from glob import glob

n_fft = 1024

def gen_pulsos(fp, N, fs):
    """
    Genera un tren de impulsos periodico en el tiempo.
    fp: frecuencia fundamental (pitch) del tren de impulsos [Hz].
    N: cantidad de puntos que posee el array de la secuencia generada.
    fs: frecuencia de muestreo [Hz].
    Retorna: tren de impulsos (con varianza normalizada) de frecuencia fp.
    """
    M = round(fs / fp)
    p = np.zeros(N)
    p[0::M] = np.sqrt(fs / fp)
    return p

def pitch_sintetico(i, fs=8000):
    """
    Genera una frecuencia de pitch artificial para sustituir la frecuencia real
    Recibe: i (índice del segmento actual), fs (sample rate)
    Retorna: frecuencia de pitch artificial
    """
    fc, fa, f1, f2 = 200, 100, 250, 71
    return fc + fa*np.sin(2*np.pi*f1/fs*i) * np.sin(2*np.pi*f2/fs*i)

def param_lpc(xs, P):
    xs = xs.astype(float)
    xs -= np.mean(xs)
    xs /= np.max(xs)
    xs /= np.var(xs)
    Rxx = np.correlate(xs, xs, mode='full')
    centro = len(Rxx)//2
    Rx = Rxx[centro : centro + P + 1]
    R = toeplitz(Rx[:P])
    inv_R = np.linalg.inv(R)
    r = Rx[1:P+1]
    a = inv_R@r
    G = np.sqrt(Rx[0]-np.dot(a, r))
    return a, G

def calc_Su(fs, n_fft, es_sonora, fp):
    if es_sonora:
        Np = int(round(fs/fp))
        u = np.zeros(n_fft)
        u[::Np] = 1
    else:
        u = np.random.randn(n_fft)
    U = np.fft.rfft(u)
    Su = np.abs(U)**2
    return Su

def psd_lpc(a, G, Su):
    P = len(a)
    w = np.linspace(0, np.pi, len(Su), endpoint=False)
    exp_matrix = np.exp(-1j * w[:, None] * np.arange(1, P+1)[None, :])
    A = 1 - exp_matrix @ a
    H = G / A
    Sx = np.abs(H)**2 * Su
    return w, Sx

def graficos(xs, P, fs, es_sonora, fp, titulo, carpeta_graficos):
    cant_muestras = len(xs)
    duracion = cant_muestras / fs
    t = np.linspace(0, duracion, cant_muestras)

    fig, axs = plt.subplots(2, 1, figsize=(10, 6))
    fig.suptitle(titulo, fontsize=16)

    axs[0].plot(t, xs)
    axs[0].set_xlabel("t [s]")
    axs[0].set_ylabel("x(t)")
    axs[0].set_title("respuesta temporal")
    axs[0].set_ylim(-10000, 10000)
    axs[0].set_xlim(0, 0.1)

    Sx = np.fft.rfft(xs, n=n_fft)
    Sx_db = 10 * np.log10(np.abs(Sx))
    W = np.linspace(0, np.pi, len(Sx), endpoint=False)

    axs[1].plot(W, Sx_db, label="Periodograma de la señal original")
    axs[1].set_title("periodograma de la señal original")
    axs[1].set_ylabel("PSD [dB]")
    axs[1].set_xlabel(r"$\omega$ [rad/muestra]")
    axs[1].set_xlim(0, 3)

    colores = ["red", "green", "violet"]
    for p, color in zip(P, colores):
        a, G = param_lpc(xs, p)
        print(f"\n{titulo} con orden {p}")
        print(f"Ganancia: {G}")
        print(f"coeficientes de a: {a}")
        Su = calc_Su(fs, n_fft, es_sonora, fp)
        W_lpc, Sx_lpc = psd_lpc(a, G, Su)
        Sx_lpc_db = 10 * np.log10(np.abs(Sx_lpc))
        axs[1].plot(W_lpc, Sx_lpc_db, label=f"Periodograma estimado por LPC, P = {p}", color=color)

    axs[1].legend()
    plt.tight_layout()

    nombre_base = os.path.splitext(os.path.basename(titulo))[0]
    nombre = nombre_base + "_grafico.png"
    ruta_salida = os.path.join(carpeta_graficos, nombre)
    plt.savefig(ruta_salida, dpi=300)
    plt.show()

def error(xs, a):
    coeficientes = np.concatenate(([1], -a))
    e = signal.lfilter(coeficientes, [1], xs)
    return e

def pitch_lpc(xs, a, alpha, fs):
    e = error(xs, a)
    Ree = np.correlate(e, e, mode="full")
    centrado = len(Ree)//2
    Re = Ree[centrado+1:]
    sigma2 = np.var(e)
    if sigma2 < 1e-12:
        return 0
    Re_normalizado = Re/sigma2
    picos, proposiciones = signal.find_peaks(Re_normalizado, height=alpha)
    alturas = proposiciones["peak_heights"]
    if len(picos) == 0:
        return 0
    maximo = np.argmax(alturas)
    k_max = picos[maximo]+1
    fp = fs/k_max
    return fp

def graficos_2b(xs, x_sintetica, fs, titulo, carpeta_graficos):
    n_fft = 1024
    Sx = np.fft.rfft(xs, n=n_fft)
    Sx_db = 20 * np.log10(np.abs(Sx))
    Sx_db -= np.max(Sx_db)
    Sx_sintetica = np.fft.rfft(x_sintetica, n=n_fft)
    Sx_sintetica_db = 20 * np.log10(np.abs(Sx_sintetica))
    Sx_sintetica_db -= np.max(Sx_sintetica_db)
    W = np.linspace(0, np.pi, len(Sx_db), endpoint=False)
    plt.figure(figsize=(8, 5))
    plt.title(titulo)
    plt.plot(W, Sx_db, label="Original")
    plt.plot(W, Sx_sintetica_db, label="Sintético LPC", linestyle="--")
    plt.xlabel("ω [rad/muestra]")
    plt.ylabel("PSD [dB]")
    plt.xlim(0, 3)
    plt.legend()
    plt.tight_layout()
    nombre = os.path.basename(titulo).replace(".wav", "") + "_2b.png"
    ruta_salida = os.path.join(carpeta_graficos, nombre)
    plt.savefig(ruta_salida, dpi=300)
    plt.show()



carpeta          = os.path.join(os.getcwd(), "Archivos")
carpeta_ej_1     = os.path.join(os.getcwd(), "salidas", "ej_1")
carpeta_ej_2     = os.path.join(os.getcwd(), "salidas", "ej_2")
carpeta_ej_3     = os.path.join(os.getcwd(), "salidas", "ej_3")

os.makedirs(carpeta_ej_1, exist_ok=True)
os.makedirs(carpeta_ej_2, exist_ok=True)
os.makedirs(carpeta_ej_3, exist_ok=True)

ruta = os.path.join(carpeta, '*.wav')
archivos = glob(ruta)
print(archivos)

# Parámetros generales
N = 1024
win = np.hanning(N)
P = [5, 10, 30]
P_lpc = 12
alpha = 0.2

data_lpc = []

# item 1.a
for archivo in archivos:
    fs, x = wav.read(archivo)
    nombre = os.path.basename(archivo)
    if nombre in ["a.wav", "e.wav", "s.wav", "sh.wav"]:
        graficos(x, P, fs, True, 200, nombre, carpeta_ej_1)

# item 2.b
for archivo in archivos:
    nombre = os.path.basename(archivo)
    fs, x = wav.read(archivo)
    cant_muestras = len(x)
    a, G = param_lpc(x, P_lpc)

    if nombre == "a.wav":
        fp = pitch_lpc(x, a, alpha, fs)
        u = gen_pulsos(fp, cant_muestras, fs)
        den = np.concatenate(([1.0], -a))
        x_sintetica = signal.lfilter([G], den, u)
        x_sintetica /= np.max(np.abs(x_sintetica))
        salida = os.path.join(carpeta_ej_2, nombre.replace(".wav", "_2b_sintetico.wav"))
        wav.write(salida, fs, x_sintetica.astype(np.float32))
        graficos_2b(x, x_sintetica, fs, nombre, carpeta_ej_2)

    if nombre == "s.wav":
        u = np.random.randn(cant_muestras)
        den = np.concatenate(([1.0], -a))
        x_sintetica = signal.lfilter([G], den, u)
        x_sintetica /= np.max(np.abs(x_sintetica))
        salida = os.path.join(carpeta_ej_2, nombre.replace(".wav", "_2b_sintetico.wav"))
        wav.write(salida, fs, x_sintetica.astype(np.float32))
        graficos_2b(x, x_sintetica, fs, nombre, carpeta_ej_2)

# items 3.a, 3.b, 3.c, 3.d — procesa todos los .wav de la carpeta
for archivo in archivos:
    fs, x = wav.read(archivo)
    x = x.astype(float)
    if x.ndim > 1:
        x = x.mean(axis=1)

    hop = N // 2
    nombre = os.path.basename(archivo)

    # --- 3.a: pitch real estimado por LPC ---
    data_lpc = []
    for i, inicio in enumerate(range(0, len(x)-N+1, hop)):
        segmento = x[inicio:inicio+N] * win
        a, G = param_lpc(segmento, P_lpc)
        fp = pitch_lpc(segmento, a, alpha, fs)
        data_lpc.append((a, G, fp))

    señal_reconstruida = np.zeros(len(x))
    for i, (a, G, fp) in enumerate(data_lpc):
        inicio = i * hop
        fin = inicio + N
        if fin > len(x):
            break
        u = gen_pulsos(fp, N, fs) if fp > 0 else np.random.randn(N)
        den = np.concatenate(([1], -a))
        seg = signal.lfilter([G], den, u) * win
        señal_reconstruida[inicio:fin] += seg

    señal_reconstruida /= np.max(np.abs(señal_reconstruida))
    wav.write(os.path.join(carpeta_ej_3, "salidaa_" + nombre), fs, señal_reconstruida.astype(np.float32))
    print(f"3.a guardado: salidaa_{nombre}")

    # --- 3.b: pitch fijo 200 Hz ---
    data_lpc = []
    for i, inicio in enumerate(range(0, len(x)-N+1, hop)):
        segmento = x[inicio:inicio+N] * win
        a, G = param_lpc(segmento, P_lpc)
        data_lpc.append((a, G))

    señal_reconstruida = np.zeros(len(x))
    for i, (a, G) in enumerate(data_lpc):
        inicio = i * hop
        fin = inicio + N
        if fin > len(x):
            break
        u = gen_pulsos(200, N, fs)
        den = np.concatenate(([1], -a))
        seg = signal.lfilter([G], den, u) * win
        señal_reconstruida[inicio:fin] += seg

    señal_reconstruida /= np.max(np.abs(señal_reconstruida))
    wav.write(os.path.join(carpeta_ej_3, "salidab_" + nombre), fs, señal_reconstruida.astype(np.float32))
    print(f"3.b guardado: salidab_{nombre}")

    # --- 3.c: excitación de ruido blanco ---
    data_lpc = []
    for i, inicio in enumerate(range(0, len(x)-N+1, hop)):
        segmento = x[inicio:inicio+N] * win
        a, G = param_lpc(segmento, P_lpc)
        data_lpc.append((a, G))

    señal_reconstruida = np.zeros(len(x))
    for i, (a, G) in enumerate(data_lpc):
        inicio = i * hop
        fin = inicio + N
        if fin > len(x):
            break
        u = np.random.randn(N)
        den = np.concatenate(([1], -a))
        seg = signal.lfilter([G], den, u) * win
        señal_reconstruida[inicio:fin] += seg

    señal_reconstruida /= np.max(np.abs(señal_reconstruida))
    wav.write(os.path.join(carpeta_ej_3, "salidac_" + nombre), fs, señal_reconstruida.astype(np.float32))
    print(f"3.c guardado: salidac_{nombre}")

    # --- 3.d: pitch sintético variable ---
    data_lpc = []
    for i, inicio in enumerate(range(0, len(x)-N+1, hop)):
        segmento = x[inicio:inicio+N] * win
        a, G = param_lpc(segmento, P_lpc)
        fp = pitch_sintetico(i)
        data_lpc.append((a, G, fp))

    señal_reconstruida = np.zeros(len(x))
    for i, (a, G, fp) in enumerate(data_lpc):
        inicio = i * hop
        fin = inicio + N
        if fin > len(x):
            break
        u = gen_pulsos(fp, N, fs) if fp > 0 else np.random.randn(N)
        den = np.concatenate(([1], -a))
        seg = signal.lfilter([G], den, u) * win
        señal_reconstruida[inicio:fin] += seg

    señal_reconstruida /= np.max(np.abs(señal_reconstruida))
    wav.write(os.path.join(carpeta_ej_3, "salidad_" + nombre), fs, señal_reconstruida.astype(np.float32))
    print(f"3.d guardado: salidad_{nombre}")
