# 🎙️ Sintetizador de Voz con LPC — Procesos Estocásticos (86.09)

Implementación de un sintetizador de voz basado en **Codificación Predictiva Lineal (LPC)**,
desarrollado como Trabajo Práctico Integrador para la materia Procesos Estocásticos de la
Facultad de Ingeniería, UBA.

El modelo imita la voz humana reproduciendo el comportamiento del flujo de aire al pasar
por las cuerdas vocales y el tracto vocal. El sistema se describe mediante el siguiente modelo LTI:
```
H(z) = G / (1 - Σ aₖ z⁻¹)
```

donde **G** es la ganancia y los coeficientes **aₖ** representan el tracto vocal.

El modelo distingue dos tipos de sonidos:
- **Habla sonora** (vocales): la excitación es un tren de impulsos periódicos
- **Habla sorda** (fricativas): la excitación es ruido blanco gaussiano

---

## 📌 Ejercicios

### Ejercicio 1 — Estimación de parámetros LPC

- Estima los coeficientes **A** (filtro del tracto vocal) y la ganancia **G** resolviendo el sistema de Yule-Walker
- Grafica la respuesta temporal y el periodograma original vs el estimado por LPC
- Analiza vocales (`a`, `e`) y fricativas (`s`, `sh`) con órdenes P = 5, 10 y 30

Comportamiento según el orden P:
- **P = 5** → modelo parsimonioso, captura 2-3 formantes principales, menor riesgo de sobreajuste
- **P = 10** → buen compromiso, distingue los primeros 3-4 formantes
- **P = 30** → modelado más fino, picos más estrechos, pero puede aparecer ruido espectral artificial

---

### Ejercicio 2 — Síntesis de fonemas

- **Sonidos sonoros** (vocal `a`): se excita el filtro LPC con un **tren de impulsos periódico** cuya frecuencia es el pitch estimado
- **Sonidos fricativos** (consonante `s`): se excita con **ruido blanco gaussiano**
- La función `pitch_lpc()` detecta automáticamente si el sonido tiene pitch o no — si no detecta ningún pico retorna 0, indicando ausencia de pitch
- Compara la PSD original vs la sintetizada para validar el modelo

Para la vocal `a` la reconstrucción mantiene sus formantes y reproduce con éxito la periodicidad natural. Para la consonante `s` el ruido blanco como excitador genera un espectro ruidoso y extendido, como es esperable en sonidos fricativos.

---

### Ejercicio 3 — Síntesis de señales de voz completas

Reconstrucción cuadro a cuadro con ventana de Hanning y solapamiento del 50% (método overlap-add).
Cada segmento de N=1024 muestras se analiza por separado, estimando sus propios coeficientes LPC, ganancia y pitch.

| Variante | Excitación | Resultado |
|---|---|---|
| **3a** | Pitch real estimado por LPC | Reconstrucción más fiel al original |
| **3b** | Pitch fijo 200 Hz | Suena robótico, consonantes pierden su carácter fricativo |
| **3c** | Ruido blanco puro | Similar a un susurro, se pierden los tonos pero se distinguen los fonemas |
| **3d** | Pitch sintético variable y modulado | Prosodia artificial, modulación perceptualmente clara pero no natural |

La reconstrucción más fiel se obtiene en **3a**. Imponer un pitch fijo o eliminarlo deteriora fuertemente la naturalidad, y aplicar un pitch artificial altera la prosodia de manera perceptible.

---

## 🚀 Cómo usar

1. Cloná el repo
2. Creá una carpeta `Archivos/` en el mismo lugar que el script
3. Poné tus archivos `.wav` adentro
4. Corrés el script:
```bash
python TP_LPC_Estoca.py
```

Las salidas se generan automáticamente en:
```
salidas/
├── ej_1/   → gráficos de respuesta temporal y PSD
├── ej_2/   → audios sintetizados + gráficos comparativos
└── ej_3/   → audios reconstruidos (salidaa, salidab, salidac, salidad)
```

---

## 🎵 Archivos .wav esperados

| Archivo | Tipo | Descripción |
|---|---|---|
| `a.wav`, `e.wav` | Sonoro | Vocales con pitch definido |
| `s.wav`, `sh.wav` | Fricativo | Consonantes sin pitch |
| `audio*.wav` | Voz completa | Señales completas para el ejercicio 3 |

---



## 👥 Autor

- Nicolás Henault (112104)


Facultad de Ingeniería, UBA — Procesos Estocásticos (86.09) — 2º Cuatrimestre 2025