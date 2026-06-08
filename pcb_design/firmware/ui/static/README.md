# Static assets

El frontend depende de **uPlot** para los gráficos. Copiar manualmente
(NO bundlear con npm — el Pico no tiene Node):

```
ui/static/uPlot.iife.min.js     (≈45 KB)
ui/static/uPlot.min.css         (≈ 4 KB)
```

Descarga: https://github.com/leeoniya/uPlot/tree/master/dist

Total ocupado en flash interna: ~80 KB (index.html + style.css + app.js +
uPlot). Sobra de los 4 MB de la Pico 2 W.

Si la flash empieza a ir justa, mover uPlot a SD y servirlo bajo demanda.
