# Анализ дефицита совместной неандертальской интрогрессии

Пайплайн статистического анализа дефицита совместного присутствия неандертальских
сегментов в парах генов на разных хромосомах.

## Предварительный шаг: DAIseg

Этот пайплайн начинается после метода DAIseg и на вход берёт его результат.

DAIseg — внешний инструмент. Его нужно запустить отдельно. Данному пайплайну на вход подаются:

- TSV с координатами неандертальских сегментов по хромосомам (выход DAIseg);
- callability-маски по хромосомам;
- аннотация генов RefGene (hg19).

Репозиторий метода: https://github.com/Genomics-HSE/DAIseg

## Входные данные

Первый скрипт (`build_matrix.py`) принимает три входа. Форматы заданы тем, как их
читает код, и важны — колонки должны совпадать.

**1. Аннотация генов** (`--genes`) — BED без заголовка, 4 колонки через табуляцию:

```
chrom   start   end   gene
```

Сборка hg19/GRCh37. Используются только аутосомы (1–22); префикс `chr` допускается
и с ним, и без.

**2. Callability-маски** (`--coverage-pattern`) — по одному файлу на хромосому,
без заголовка, 7 колонок:

```
chrom   start   end   nvar   pos_in_mask   win_len   coverage
```

Окна по 1000 п.н.; это выход шага расчёта callability. В пути символы `{}`
заменяются номером хромосомы, например `callability/chr{}.bed`.

**3. Сегменты DAIseg** (`--segments-pattern`) — по одному TSV на хромосому,
**с заголовком**, колонки:

```
Sample   CHROM   Start   End   Length
```

Имя образца вида `HG01500_1`, где суффикс `_1`/`_2` — гаплоидная копия (скрипт
объединяет их в одного индивида). Это прямой выход DAIseg. В пути `{}` заменяется
номером хромосомы, например `daiseg_segments/chr{}.tsv`.

## Структура

| Файл | Назначение |
|------|------------|
| `build_matrix.py` | Строит бинарную матрицу «индивиды × гены» из сегментов DAIseg, callability-масок и аннотации генов. Сохраняет `matrix_IBS.npz`. |
| `fisher_test.py` | Односторонний точный тест Фишера по всем межхромосомным парам. Сохраняет `all_pairs.tsv`. |
| `postfilter_fdr.py` | FDR-коррекция (Бенджамини–Хохберг) с фильтром по `E11`. Показывает, что формально значимых пар нет. |
| `select_candidates.py` | Эвристический отбор пар с большим размером эффекта (`p`, `D`, `E11`) — разведочный список. |
| `permutation_test_global.py` | Глобальный перестановочный тест устойчивости разведочного списка. |
| `correlation.py` | Знаковый коэффициент корреляции `r` между бинарными признаками пар. |
| `report.py` | Печатает сводку по всем этапам. Единственный файл, который выводит что-либо на экран. |

Все расчётные скрипты работают молча. Для просмотра результатов используется
`report.py`.

## Запуск

В `--coverage-pattern` и `--segments-pattern` символы `{}` заменяются номером
хромосомы (по умолчанию обрабатываются хромосомы 1–22).

```bash
# 1. Бинарная матрица «индивиды × гены»
python build_matrix.py \
    --genes hg19_genes.bed \
    --coverage-pattern callability/chr{}.bed \
    --segments-pattern daiseg_segments/chr{}.tsv \
    --output matrix_IBS.npz

# 2. Точный тест Фишера по всем межхромосомным парам
python fisher_test.py --matrix matrix_IBS.npz --output all_pairs.tsv

# 3. FDR-коррекция (с фильтром E11 >= 5; кандидатов не даёт)
python postfilter_fdr.py --all-pairs all_pairs.tsv --output candidates_fdr.tsv --min-E11 5

# 4. Эвристический отбор пар с большим эффектом (разведочный список из 71 пары)
python select_candidates.py --all-pairs all_pairs.tsv --output candidates_main.tsv

# 5. Глобальный перестановочный тест
python permutation_test_global.py --matrix matrix_IBS.npz --output permutation.npz

# 6. Оценка корреляции бинарных признаков (знаковый r)
python correlation.py --matrix matrix_IBS.npz --candidates candidates_main.tsv --output correlation.tsv

# 7. Сводка по всем этапам
python report.py \
    --matrix matrix_IBS.npz \
    --fisher fisher_stats.json \
    --postfilter postfilter_stats.json \
    --select select_stats.json \
    --perm permutation.npz \
    --ld corr_stats.json
```
