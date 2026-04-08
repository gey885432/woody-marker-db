import streamlit as st
import pandas as pd
import plotly.express as px

# ---------- 页面全局配置 ----------
st.set_page_config(
    page_title="WoodyMarker | scRNA-seq Database",
    layout="wide",
    page_icon="🌿",
    initial_sidebar_state="expanded"
)

CSV_PATH = "merged_all_markers.csv"

# ---------- 深度美化 CSS ----------
st.markdown(
    """
    <style>
    /* 全局字体与背景 */
    @import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap');
    html, body, [class*="css"] {
        font-family: 'Inter', sans-serif;
    }
    .main {
        background-color: #f8fafc;
    }
    
    /* 标题与文字主题色 */
    h1, h2, h3 {
        color: #064e3b !important;
        font-weight: 700 !important;
    }
    
    /* 顶部指标卡片美化 */
    div[data-testid="stMetric"] {
        background-color: #ffffff;
        border: 1px solid #e2e8f0;
        border-radius: 12px;
        padding: 16px 20px;
        box-shadow: 0 4px 6px -1px rgba(0, 0, 0, 0.05);
        border-left: 5px solid #10b981;
        transition: all 0.3s ease;
    }
    div[data-testid="stMetric"]:hover {
        transform: translateY(-4px);
        box-shadow: 0 10px 15px -3px rgba(0, 0, 0, 0.1);
        border-left: 5px solid #059669;
    }
    
    /* 按钮美化 */
    div.stButton > button, div.stDownloadButton > button {
        background-color: #059669;
        color: white;
        border-radius: 8px;
        border: none;
        font-weight: 600;
        padding: 0.5rem 1rem;
        transition: all 0.3s ease;
    }
    div.stButton > button:hover, div.stDownloadButton > button:hover {
        background-color: #047857;
        box-shadow: 0 4px 12px rgba(5, 150, 105, 0.3);
        color: white;
    }
    
    /* 隐藏 DataFrame 的默认行索引 */
    thead tr th:first-child {display:none}
    tbody th {display:none}
    </style>
    """,
    unsafe_allow_html=True
)

# ---------- 数据加载与清洗 ----------
@st.cache_data
def load_data(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)

    # 规范化列名
    rename_map = {"pct.1": "pct_1", "pct.2": "pct_2"}
    df = df.rename(columns=rename_map)

    expected = [
        "gene", "p_val", "p_val_adj", "pct_1", "pct_2",
        "avg_log2FC", "cell_type", "species", "tissue", "dataset"
    ]

    missing = [c for c in expected if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    # 清除首尾空格并转换为字符串
    for c in ["gene", "cell_type", "species", "tissue", "dataset"]:
        df[c] = df[c].astype(str).str.strip()

    return df[expected]

# ---------- 侧边栏过滤器 ----------
def apply_filters(df: pd.DataFrame):
    st.sidebar.title("🌿 Data Filters")
    st.sidebar.markdown("Refine your dataset using the parameters below.")
    st.sidebar.divider()

    st.sidebar.subheader("📌 Categorical Filters")
    species_list = ["All"] + sorted(df["species"].dropna().unique().tolist())
    tissue_list = ["All"] + sorted(df["tissue"].dropna().unique().tolist())
    celltype_list = ["All"] + sorted(df["cell_type"].dropna().unique().tolist())
    dataset_list = ["All"] + sorted(df["dataset"].dropna().unique().tolist())

    species = st.sidebar.selectbox("Species", species_list)
    tissue = st.sidebar.selectbox("Tissue", tissue_list)
    cell_type = st.sidebar.selectbox("Cell Type", celltype_list)
    dataset = st.sidebar.selectbox("Dataset", dataset_list)

    st.sidebar.divider()
    st.sidebar.subheader("⚙️ Quantitative Filters")
    gene_keyword = st.sidebar.text_input("🔍 Gene Keyword", placeholder="e.g., AT1G, Ptr_")
    min_logfc = st.sidebar.slider("Min avg_log2FC", min_value=0.0, max_value=float(df["avg_log2FC"].max()) if not df.empty else 5.0, value=0.0, step=0.25)
    max_padj = st.sidebar.number_input("Max p_val_adj", value=0.05, min_value=0.0, max_value=1.0, step=0.01, format="%.4f")

    out = df.copy()

    if species != "All": out = out[out["species"] == species]
    if tissue != "All": out = out[out["tissue"] == tissue]
    if cell_type != "All": out = out[out["cell_type"] == cell_type]
    if dataset != "All": out = out[out["dataset"] == dataset]
    if gene_keyword: out = out[out["gene"].str.contains(gene_keyword, case=False, na=False)]

    out = out[(out["avg_log2FC"] >= min_logfc) & (out["p_val_adj"] <= max_padj)]

    return out

# ---------- 核心试图渲染 ----------
def show_overview(df: pd.DataFrame):
    col1, col2, col3, col4 = st.columns(4)
    col1.metric("🧬 Total Markers", f"{len(df):,}")
    col2.metric("🌳 Species", df["species"].nunique())
    col3.metric("🔬 Cell Types", df["cell_type"].nunique())
    col4.metric("📚 Datasets", df["dataset"].nunique())

# 定义表格列的专业格式 (复用)
TABLE_CONFIG = {
    "p_val": st.column_config.NumberColumn("p_val", format="%.2e"),
    "p_val_adj": st.column_config.NumberColumn("p_val_adj", format="%.2e"),
    "avg_log2FC": st.column_config.NumberColumn("avg_log2FC", format="%.3f"),
    "pct_1": st.column_config.ProgressColumn("pct_1", format="%.2f", min_value=0, max_value=1),
    "pct_2": st.column_config.ProgressColumn("pct_2", format="%.2f", min_value=0, max_value=1),
}

# ---------- 主函数 ----------
def main():
    st.markdown("<h1>🌿 Woody Plant scRNA Marker Database</h1>", unsafe_allow_html=True)
    st.markdown("<p style='color: #64748b; font-size: 1.1rem;'>A comprehensive, searchable marker-gene resource for woody plant single-cell transcriptomic datasets.</p>", unsafe_allow_html=True)

    try:
        df = load_data(CSV_PATH)
    except Exception as e:
        st.error(f"Failed to load data: {e}")
        st.info("Please ensure 'merged_all_markers.csv' is in the current directory.")
        st.stop()

    # 应用过滤并显示概览
    filtered = apply_filters(df)
    show_overview(filtered)
    st.write("") 

    # 如果数据为空，提前阻断避免图表报错
    if filtered.empty:
        st.warning("⚠️ No markers match the current filter criteria. Please adjust your filters in the sidebar.")
        st.stop()

    tab1, tab2, tab3, tab4 = st.tabs(
        ["🗂️ Browse Markers", "📈 Top Markers", "🧬 Gene Detail", "📊 Database Summary"]
    )

    # ---------- Tab 1: Browse Markers ----------
    with tab1:
        c1, c2 = st.columns([3, 1])
        c1.subheader(f"Filtered Results: {len(filtered):,}")
        with c2:
            st.download_button(
                label="📥 Download CSV",
                data=filtered.to_csv(index=False).encode("utf-8-sig"),
                file_name="filtered_markers.csv",
                mime="text/csv",
                use_container_width=True
            )

        st.dataframe(
            filtered,
            use_container_width=True,
            height=500,
            column_config=TABLE_CONFIG,
            hide_index=True
        )

    # ---------- Tab 2: Top Markers ----------
    with tab2:
        st.subheader("Top Markers Visualization")

        c1, c2 = st.columns(2)
        with c1:
            top_n = st.slider("Select Top N", min_value=10, max_value=200, value=30, step=10)
        with c2:
            sort_by = st.selectbox("Sort metric", ["avg_log2FC", "p_val_adj", "pct_1", "pct_2"])

        ascending = True if sort_by == "p_val_adj" else False
        top_df = filtered.sort_values(sort_by, ascending=ascending).head(top_n)

        # Plotly 水平柱状图
        fig_bar = px.bar(
            top_df, 
            x=sort_by, 
            y="gene", 
            color="cell_type",
            orientation='h',
            hover_data=["species", "tissue", "p_val_adj"],
            title=f"Top {top_n} Genes by {sort_by}",
            color_discrete_sequence=px.colors.qualitative.Set2
        )
        fig_bar.update_layout(yaxis={'categoryorder': 'total ascending'}, height=500)
        st.plotly_chart(fig_bar, use_container_width=True)

        st.dataframe(top_df, use_container_width=True, column_config=TABLE_CONFIG, hide_index=True)

    # ---------- Tab 3: Gene Detail ----------
    with tab3:
        st.subheader("Single Gene Expression Profile")

        gene_list = sorted(filtered["gene"].dropna().unique().tolist())
        selected_gene = st.selectbox("Select a target gene to investigate:", gene_list)

        gene_df = filtered[filtered["gene"] == selected_gene].copy()

        info_col1, info_col2, info_col3, info_col4 = st.columns(4)
        info_col1.metric("Records Found", len(gene_df))
        info_col2.metric("Species", gene_df["species"].nunique())
        info_col3.metric("Cell Types", gene_df["cell_type"].nunique())
        info_col4.metric("Max log2FC", round(gene_df['avg_log2FC'].max(), 3))
        
        st.markdown(f"#### Expression (Log2FC) across Cell Types for `{selected_gene}`")
        # 绘制该基因在不同细胞类型中的表达情况
        fig_gene = px.bar(
            gene_df, 
            x="cell_type", 
            y="avg_log2FC", 
            color="species",
            hover_data=["tissue", "p_val_adj"],
            barmode="group",
            color_discrete_sequence=px.colors.qualitative.Pastel
        )
        fig_gene.update_layout(height=400, xaxis_title="Cell Type", yaxis_title="Average Log2FC")
        st.plotly_chart(fig_gene, use_container_width=True)

        st.markdown("#### Record Details")
        st.dataframe(
            gene_df.sort_values("avg_log2FC", ascending=False),
            use_container_width=True,
            column_config=TABLE_CONFIG,
            hide_index=True
        )

    # ---------- Tab 4: Summary ----------
    with tab4:
        st.subheader("Global Distribution Summary")

        left, right = st.columns(2)

        with left:
            st.markdown("**Markers Breakdown by Species**")
            species_summary = filtered["species"].value_counts().reset_index()
            species_summary.columns = ["species", "marker_count"]
            
            fig_pie = px.pie(
                species_summary, 
                values="marker_count", 
                names="species",
                hole=0.4,
                color_discrete_sequence=px.colors.sequential.Greens_r
            )
            st.plotly_chart(fig_pie, use_container_width=True)

        with right:
            st.markdown("**Top Cell Types by Marker Count**")
            celltype_summary = filtered["cell_type"].value_counts().reset_index().head(15)
            celltype_summary.columns = ["cell_type", "marker_count"]
            
            fig_ct = px.bar(
                celltype_summary, 
                x="marker_count", 
                y="cell_type", 
                orientation='h',
                color="marker_count",
                color_continuous_scale="Greens"
            )
            fig_ct.update_layout(yaxis={'categoryorder':'total ascending'})
            st.plotly_chart(fig_ct, use_container_width=True)

        st.markdown("---")
        st.markdown("**Detailed Matrix: Species vs Cell Type**")
        species_celltype_summary = (
            filtered.groupby(["species", "cell_type"], as_index=False)
            .size()
            .rename(columns={"size": "marker_count"})
            .sort_values("marker_count", ascending=False)
        )
        st.dataframe(species_celltype_summary, use_container_width=True, hide_index=True)

    # 底部帮助信息
    st.markdown("---")
    with st.expander("ℹ️ Database Documentation & How to Use"):
        st.markdown(
            """
            - **Sidebar Filters**: Use the left panel to globally filter data by taxonomy, tissue origin, or specific cell clusters.
            - **Quantitative Refinement**: Search for specific gene keywords or enforce strict significance cutoffs (`avg_log2FC`, `p_val_adj`).
            - **Gene Detail Tab**: Deep dive into a specific marker gene to see its multi-species or cross-tissue expression profile.
            - **Export**: Data tables can be exported as `.csv` files matching your exact filter state for downstream pipeline usage.
            """
        )

if __name__ == "__main__":
    main()