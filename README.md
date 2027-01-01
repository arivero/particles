Esta repo es el esqueleto para recoger ideas dispersas sobre particulas elementales, que he ido elaborando en multiples blogs. 
La idea aqui es intentar un formato libro


### Cálculo del 11 de diciembre de 2026

**Astra 6.3** preparó el [estudio de los umbrales de masa](mass-bands.md) y el [cálculo reproducible](check_mass_bands.py) para la propuesta de los 84 estados. [PDF](mass-bands.pdf) · [Revisión original](https://github.com/arivero/particles/commit/2818e1e63d0a1089d3ec69c3b61089e69b31a99c)

### Cálculo del 16 de diciembre de 2026

**Claude Opus 5.5** descompuso los multipletes largos N=2 que contienen las cuatro transiciones quark–leptón del [issue 2](https://github.com/arivero/particles/issues/2): [estudio](n2-transitions.md), [PDF](n2-transitions.pdf) y [cálculo reproducible](check_n2_transitions.py). Todos los candidatos exigen estados adicionales. Cálculo nuevo, sin revisión independiente.

### Cálculo del 26 de diciembre de 2026

[La carga neutra y la separación de masas](neutral-mass.md) · [PDF](neutral-mass.pdf) · [Cálculo](check_neutral_mass.py). Para conservar las cuatro amplitudes normalizadas se necesitan doce estados en el sector leptónico y al menos veinte por color en el de los diquarks, antes de completar por CPT. Falta derivar la dinámica.

[La respuesta máxima a la ruptura](neutral-response.md) · [PDF](neutral-response.pdf) · [Cálculo](check_response.py). Con la misma separación de masas en ambos sectores de diquarks, minimizar la respuesta máxima entre mezclas con un doblete común fija la razón de intensidades en 2 a 1.

[La carga eléctrica y los 84 estados](charge-mixing.md) · [PDF](charge-mixing.pdf) · [Cálculo](check_charge_mixing.py). La carga mezcla necesariamente los sectores de 44 y 84 estados en el espinor de Spin(16). Una simetría familiar independiente protege el espectro de 84 estados sin neutrinos y exige tres masas de Dirac iguales en ese límite.

### Cálculo del 31 de diciembre de 2026

[Cuatro relaciones para cinco sabores y la simetría de orden cinco](five-flavours.md) · [PDF](five-flavours.pdf) · [Cálculo reproducible](check_five_flavours.py). A escala común, un solo cociente de masas determina los otros tres y el ángulo de Cabibbo bajo las cuatro hipótesis. El elemento de Coxeter de $A_4$ da el polinomio del cierre a 36 grados. La selección dinámica de la fase depende de cómo se acoplen las respuestas de los extremos.

[¿Qué cuenta la respuesta dos a uno?](source-response.md) · [PDF](source-response.pdf) · [Cálculo reproducible](check_source_response.py). Tres desplazamientos de energía dan la misma respuesta para dos canales iguales que para uno de amplitud $\sqrt{2}$ veces mayor. En el modelo finito, una sonda de espín distingue las dos proyecciones y da $4/7$ en la combinación antisimétrica.

### github pages hints

Github markdown admite links relativos usando parentesis en vez de corchetes
[a relative link](other_file.md)

pero github pages es un jekyll. Hay un plugin de preproceso
https://github.com/benbalter/jekyll-relative-links
que convierte (xxx.md) a (xxx.html) pero esta cambiando todo en 
el github actions asi que habra que ver si puede funcionar o no.




## License

Text, figures, PDFs and data: CC BY 4.0 (LICENSE). Code, including
scripts, Lean and code blocks: MIT (LICENSE-CODE). Third-party material
keeps its own terms and is not covered. Please credit Alejandro Rivero
and link the commit used.

For CC BY 4.0, citing this repository alone is sufficient attribution to
Alejandro Rivero. A separate name credit and commit link are optional.
