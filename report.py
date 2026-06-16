import argparse
import json
import numpy as np


def report_matrix(path):
    d = np.load(path, allow_pickle=True)
    print("Бинарная матрица")
    print(f"Индивидов: {len(d['individuals'])}")
    print(f"Генов в финальной матрице: {len(d['gene_names'])}")
    print(f"Размер матрицы: {tuple(d['matrix'].shape)}")
    if 'stat_chroms' in d.files:
        print()
        print(f"{'Хр.':<7}{'аннот.':>9}{'c>=0.5':>9}{'f>=0.01':>9}{'сегм.':>10}")
        ch = d['stat_chroms']
        for i in range(len(ch)):
            print(f"{'chr' + str(ch[i]):<7}{int(d['stat_annot'][i]):>9}"
                  f"{int(d['stat_after_cj'][i]):>9}{int(d['stat_after_fj'][i]):>9}"
                  f"{int(d['stat_segments'][i]):>10}")
        print(f"{'Всего':<7}{int(d['stat_annot'].sum()):>9}{int(d['stat_after_cj'].sum()):>9}"
              f"{int(d['stat_after_fj'].sum()):>9}{int(d['stat_segments'].sum()):>10}")


def report_fisher(path):
    with open(path, encoding='utf-8') as f:
        s = json.load(f)
    print("Тест Фишера")
    print(f"Протестировано межхромосомных пар: {s['n_pairs']:,}")
    print(f"Минимальное p: {s['min_p']:.3g}")


def report_postfilter(path):
    with open(path, encoding='utf-8') as f:
        s = json.load(f)
    e = s.get('min_E11', 5)
    print(f"FDR после фильтра E11 >= {e:g}")
    print(f"Пар после фильтра: {s['n_after_E11']:,}")
    if 'min_q' in s:
        print(f"Минимальное q: {s['min_q']:.3g}")
        print(f"Кандидатов с q < 0.05: {s['n_candidates']}")


def report_select(path):
    with open(path, encoding='utf-8') as f:
        s = json.load(f)
    print("Отбор")
    print(f"Критерий: p < {s['max_p']:g}, D > {s['min_D']:g}, E11 >= {s['min_E11']:g}")
    print(f"Отобрано пар: {s['n_candidates']}")


def report_perm(path):
    d = np.load(path)
    N_perm = d['N_perm']
    print("Глобальный перестановочный тест")
    print(f"Наблюдаемое число пар: {int(d['N_obs'])}")
    print(f"Среднее по перестановкам: {N_perm.mean():.2f}")
    print(f"Медиана по перестановкам: {np.median(N_perm):.1f}")
    print(f"Максимум по перестановкам: {int(N_perm.max())}")
    print(f"p_global: {float(d['p_global']):.4g}")


def report_ld(path):
    with open(path, encoding='utf-8') as f:
        s = json.load(f)
    print("Корреляция бинарных признаков")
    print(f"Пар: {s['n_pairs']}")
    print(f"r от {s['min_r']:.2f} до {s['max_r']:.2f}, медиана {s['median_r']:.2f}")
    print(f"С отрицательным r: {s['n_negative']} из {s['n_pairs']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--matrix', default=None)
    ap.add_argument('--fisher', default=None)
    ap.add_argument('--postfilter', default=None)
    ap.add_argument('--select', default=None)
    ap.add_argument('--perm', default=None)
    ap.add_argument('--ld', default=None)
    args = ap.parse_args()
    sections = [(args.matrix, report_matrix), (args.fisher, report_fisher),
                (args.postfilter, report_postfilter), (args.select, report_select),
                (args.perm, report_perm), (args.ld, report_ld)]
    for path, fn in sections:
        if path:
            fn(path)
            print()


if __name__ == '__main__':
    main()