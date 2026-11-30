# include("../main_parser_op.jl")
# include("../ast_nodes.jl")
# include("ir_builder.jl")
# include("ir.jl")
# include("utils.jl")

include("ir_type_inheritance.jl")
include("ir_rule_generation.jl")
include("ir_parameter_section.jl")
include("ir_types_section.jl")
include("ir_models_section.jl")
include("ir_functions_section.jl")
include("ir_simulations_section.jl")

import .IRRuleGeneration: ir_rules_section!, is_pde_clause, ir_mesh_generator
import .IRTypeInheritance: reset_type_hierarchy!, register_type!
import .IRBuildUtils: emit, build, IRBuilder, build_sameline
import ..AstNodes: IntegerNode, FloatNode, IdentifierNode, BinaryOpNode, GroupNode, CallNode, IndexAccessNode, ArrayLiteralNode, NamedParameterNode, UnaryOpNode, RuleSectionNode, ViaClauseNode

import ..Tokens: IntegerToken, FloatToken, PositionToken, LiteralToken, ErrorToken, OperatorToken
import .IRUtils: get_value, convert_type_name, convert_type_node, write_file, TF_RUNTIME_HEADER,
        is_list_type_tensor, is_tf_array_type, is_torch_tensor_type, tf_array_size, fixed_list_dims
using OrderedCollections

# include("ir_types_section.jl")
# FIXME: Spaces should not be relevant.
# FIXME: need to fix that the rules are updating the wrong nodes.
#    seems like node counts are wrong.
using UUIDs

rules_table = Dict()
propensity_table = Dict()
type_namespace = ""
rule_namespace = ""

# Maps ix to the attribute
parameter_table = Dict()

function ir_value(ast)
    if ast == nothing
        return ""
    elseif isa(ast, IntegerNode)
        return ast.token.position.value
    elseif isa(ast, FloatNode)
        return ast.token.position.value
    elseif isa(ast, IdentifierNode)
        return get_value(ast)
    elseif isa(ast, UnaryOpNode)
        op = ast.expression.position.value
        operand_value = ir_value(ast.operand)
        return "$(op)$(operand_value)"
    elseif isa(ast, BinaryOpNode)
        left_value = ir_value(ast.lhs)
        right_value = ir_value(ast.rhs)
        op = ast.expression.position.value
        return "$(left_value) $(op) $(right_value)"
    elseif isa(ast, GroupNode)
        inner_value = ir_value(ast.expression)
        return "($(inner_value))"
    elseif isa(ast, CallNode)
        func_name = get_value(ast.func)
        args = [ir_value(arg) for arg in ast.args]
        return "$(func_name)($(join(args, ", ")))"
    else
        # For unknown node types, attempt to get the token value if possible
        try
            return ast.token.position.value
        catch
            return string(ast)
        end
    end
end

function ir_fixed_list_define(ast)
    # Handles defining a fixed list.
    list_size = ast.token[1].position.value
    list_type = ast.token[2].position.value
    return list_size, list_type
end


function ir_parameter(ast)

    params = []
    param_names = []
    param_types = []

    # (is a list, size, type)
    is_list_params = []

    if isempty(ast.token)
        return nothing, nothing, nothing, nothing
    else

        # TODO: Finish popping this.
        # should be generating the parameters
        # you need to lookahead and grab the parameter related
        # to the identifier.
        # =============================

        copy_ast = deepcopy(ast.token)
        while length(copy_ast) > 0

            each_token = popfirst!(copy_ast)

	    println("each_token: ", each_token)

            if !(each_token isa NamedParameterNode)
                throw(ErrorException(
                    "Type attributes must be named. Found unnamed attribute: '$(get_value(each_token))'.\n" *
                    "  Expected:  MyType << name : FixedList<<3, Float>> >> : Type\n" *
                    "  Got:       MyType << FixedList<<3, Float>> >> : Type\n" *
                    "  Please add a name before the ':' for each attribute."
                ))
            end

            name = get_value(each_token.name)
            type_name = get_value(each_token.parameter.name)

            println("=========> type_name: ", type_name, " name: ", name, " each_token: ", each_token, "<=========")

            # if isa(type_name, IntegerNode)
            if type_name == "Integer"
                # #int_name = "fflow_"*string(UUIDs.uuid4())[1:6]
                int_name = name

                push!(params,"\t\tint $(int_name);\n")
                push!(param_names,"$(int_name)")
                push!(param_types, "int")
                push!(is_list_params, (false, nothing, nothing))

            # elseif isa(type_name, FloatNode)
            elseif type_name == "Float"

                # float_name = "fflow_"*string(UUIDs.uuid4())[1:6]
                float_name = name

                push!(params,"\t\tdouble $(float_name);\n")
                push!(param_names,"$(float_name)")
                push!(param_types, "double")

                push!(is_list_params, (false, nothing, nothing))

            elseif type_name in ("FixedList", "TFTensor")

                # FixedList<<N, Float>> is a stack array (TFArray<N>);
                # TFTensor<<dims..., Type>> is a torch::Tensor.

                if type_name in ("FixedList", "TFTensor")
                    # A fixed list has two parameters
                    # the first one is the size
                    # the second one is the type

                    # fl_params = popfirst!(copy_ast)
                    # param_name = get_value(fl_params.name)
                    # list_params = fl_params.parameter.parameter
                    # check_params = fl_params.parameter.name

                    list_params = each_token.parameter.parameter.token
                    println("list_params: ", list_params)

                    list_size = []
                    list_type = nothing
                    while length(list_params) > 0
                        cur_par = popfirst!(list_params)
                        val = cur_par.token.position.value
                        if val == "Integer" || val == "Float" 
                            list_type = cur_par
                            break
                        else
                            push!(list_size, cur_par.token.position.value)
                        end
                    end

                    println(
                        "list_size: ", list_size, " param_name: ", list_type, " name: ", name
                    )

                    # list_size = list_params.token[1]
                    # loop until you hit the list type
                    # list_type = list_params.token[2]

                    # FixedList -> stack array, TFTensor -> torch tensor
                    use_array = type_name == "FixedList"
                    list_type_val = list_type === nothing ? "Float" : list_type.token.position.value
                    if use_array && (length(list_size) != 1 || list_type_val != "Float")
                        throw(ErrorException(
                            "Attribute '$(name)': FixedList supports only one-dimensional Float arrays " *
                            "(got <<$(join(list_size, ", ")), $(list_type_val)>>). " *
                            "Use TFTensor for multi-dimensional or Integer data."))
                    end
                    cpp_list_type = use_array ? "TFArray<$(list_size[1])>" : "torch::Tensor"

                    # (Is a list, size of list, list_type, C++ type)
                    push!(is_list_params, (true, list_size, list_type, cpp_list_type))

                    # list_name ="fflow_"* string(UUIDs.uuid4())[1:6]
                    list_name = name

                    # dim = list_size.token.position.value
                    # join the sizes by comma
                    dim = join(list_size, ", ")

                    list_type_str = list_type.token.position.value

                    convert_type = convert_type_name(list_type_str, true)

                    if use_array
                        ir = "\t\tTFArray<$(list_size[1])> $(list_name);\n"
                    else
                        ir = "\t\ttorch::Tensor $(list_name) = torch::zeros({$(dim)}, $convert_type);\n"
                    end

                    # println("ir: ", ir)
                    # exit(0)
                    # push!(params, "\t\tdouble $(list_name)[$(dim)];\n")
                    push!(params, ir)
                    push!(param_names,"$(list_name)")
                    push!(param_types, list_type)

                else
                    println("Each Token: ", each_token)
                    println("Unsupported parameter type for named parameter: $(type_name)")
                    throw(ErrorException("Only FixedList is supported as a list type for now."))
                    # TODO: Handle if the Identifer is another FoxFlow type
                    # Make sure it also has a parameter node
                end
            else
                throw(ErrorException("Unsupported parameter type: $(each_token)"))

            end

        end
        return params, param_names, param_types, is_list_params
    end
    params, param_names, param_types, is_list_params
end

function ir_type_class(ast)

    type_class_name = get_value(ast.name)
    type_class_param, param_names, param_types, is_list = ir_parameter(ast.parameter)

    return type_class_name
end

function ir_struct_like_array(param_names)
    variant_func = [
        # "\t\tstd::variant<int, float*> operator[](std::size_t index) const {\n",
        "\t\tvoid* operator[](std::size_t index) const {\n"
    ]

    for (ix, name) in enumerate(param_names)
        push!(variant_func,"\t\t\tif (index == $(ix-1)) return (void*)&$(name);\n")
    end

    variant_func = [variant_func;["\t\t\tthrow std::out_of_range(\"Index out of bounds\");\n","\t\t};\n"]]

    return variant_func
end


function ir_type_instance(ast, define_type=false, symbol_tables=nothing)
    """
    IR Type Instance
    """

    type_name = get_value(ast.name)

    type_parameters = []

    # Track for each type, what parameters does it belong to?
    if define_type == true
        symbol_tables[type_name] = Dict()
    end

    # Associate each parameter with the type and parameter position.
    type_parameters, param_names, param_types, is_list = ir_parameter(ast.parameter)

    if define_type == true
        param_count = 1
        for (ix, name) in enumerate(param_names)

            if is_list[ix][1] == true

                # Store the list as a single entry (tensor or array type)
                # instead of unrolling into individual elements.
                symbol_tables[type_name][param_count] = (is_list[ix][4], name, is_list[ix])
                param_count += 1

            else
                # It's not a list
                symbol_tables[type_name][param_count] = (param_types[ix], name, is_list[ix])
                param_count += 1
            end

        end
    end

    type_class_name = ir_type_class(ast.type)
    begin_struct = []

    # TODO: Handle identifier names
    if ast.value == nothing
        begin_struct = ["\tstruct $(type_name) : $(type_class_name) {\n"]
        begin_struct = [begin_struct;type_parameters]

        operator_like_array = ir_struct_like_array(param_names)
        begin_struct = [begin_struct;operator_like_array]

    elseif isa(ast.value, LiteralToken)

        ir_type = convert_type_name(type_class_name)
        begin_struct = ["\t"*ir_type*" $(type_name) "*"= $(ast.value.position.value);"]
    elseif isa(ast.value, IntegerNode)

        ir_type = convert_type_name(get_value(ast.type.name))
        begin_struct = ["\t"*ir_type*" $(type_name) "*"= $(ast.value.token.position.value);"]
    elseif isa(ast.value, BinaryOpNode)
        # It's a binary operation
        expression = ir_value(ast.value)
        ir_type = convert_type_name(type_class_name)
        begin_struct = ["\t"*ir_type*" $(type_name) "*"= $(expression);"]
    elseif isa(ast.value, UnaryOpNode)
        # It's a unary operation, e.g. a negative literal like -0.05
        expression = ir_value(ast.value)
        ir_type = convert_type_name(type_class_name)
        begin_struct = ["\t"*ir_type*" $(type_name) "*"= $(expression);"]

    elseif isa(ast.value, IdentifierNode)
        ir_type = convert_type_name(type_class_name)
        begin_struct = ["\t"*ir_type*" $(type_name) "*"= $(ast.value.token.position.value);"]
    end

    push!(begin_struct,"\n")
    join(begin_struct), param_names
end


function create_spatial_node_3d(instance_names)

    code_line = ["\tSpatialNode3D<StartType,Boundary,",]
    for (ix, name) in enumerate(instance_names)
        if ix != length(instance_names)
            push!(code_line, name*",")
        else
            push!(code_line, name)
        end
    end

    code_line = [code_line; ">"]
    join(code_line)
end

function link_parameter_to_node(param, node_loc, params_var)
    """
    params_var[param_name] = (param_count, node_loc)

    Node location represents in your rule, either on the lhs or rhs, where it appears in order.

    param_count represents the parameter index as it appears in the rule.
    """

    # Count params and match them to nodes
    # if the param count goes beyond 
    # the number of attributes it has for that node
    # we should jump to the next node

    param_count = 1
    for tok in param.token


        # Need to check if the parameter belongs to an edge node
        if tok isa ParameterNode
            node_loc += 1
            link_parameter_to_node(tok, node_loc, params_var)
        elseif tok isa UndirectedTypeEdgeNode
            println("an undirected edge node")
        else
            param_name = get_value(tok)
            params_var[param_name] = (param_count, node_loc)
            param_count += 1

        end
    end
end

function ir_boundary!(ir_builder)
model_boundary = 
    "
template<typename GraphType, typename CplexType, typename ParamType, typename GenType>
void add_boundary(
                    DGGML::CartesianGrid2D &reaction_grid,
                    GraphType &graph,
                    CplexType &cplex,
                    ParamType &settings, GenType &gen
            ) {

            using node_type = typename GraphType::node_type;
            using key_type = typename GraphType::key_type;
            key_type prev_key; //only the first step doesn't have a prev
            key_type first_key; //needed to complete the loop around the boundary
            // Creating Boundary
            for (auto i = 0; i < reaction_grid._nx; i++) {
                auto cardinal = reaction_grid.cardinalCellIndex(i, 0);
                double px, py;
                reaction_grid.cardinalCellToPoint(px, py, cardinal);
                key_type curr_key = gen.get_key();
                node_type node_n = {curr_key, {$type_namespace::Boundary{}, px, py, 0.0}};
                graph.addNode(node_n);
                //connect to previous node or its the first
                if (i >= 1) graph.addEdge(prev_key, curr_key);
                else first_key = curr_key;
                prev_key = curr_key;
            }

            // Note: the previous gets carried over!
            // right side interior, bottom to top
            // Creates boundary
            for (auto j = 1; j < reaction_grid._ny - 1; j++) {
                auto cardinal = reaction_grid.cardinalCellIndex(reaction_grid._nx - 1, j);
                double px, py;
                reaction_grid.cardinalCellToPoint(px, py, cardinal);
                key_type curr_key = gen.get_key();
                node_type node_n = {curr_key, {$type_namespace::Boundary{}, px, py, 0.0}};
                graph.addNode(node_n);
                //connect to previous node
                graph.addEdge(prev_key, curr_key);
                prev_key = curr_key;
            }

            // Note: the previous gets carried over!
            // top, right to left
            for (auto i = reaction_grid._nx - 1; i >= 0; i--) {
                auto cardinal = reaction_grid.cardinalCellIndex(i, reaction_grid._ny - 1);
                double px, py;
                reaction_grid.cardinalCellToPoint(px, py, cardinal);
                key_type curr_key = gen.get_key();
                node_type node_n = {curr_key, {$type_namespace::Boundary{}, px, py, 0.0}};
                graph.addNode(node_n);
                //connect to previous node
                graph.addEdge(prev_key, curr_key);
                prev_key = curr_key;
            }
            //note: the previous gets carried over!
            //left side interior, bottom to top
            // Creating boundary
            for (auto j = reaction_grid._ny - 2; j > 0; j--) {
                auto cardinal = reaction_grid.cardinalCellIndex(0, j);
                double px, py;
                reaction_grid.cardinalCellToPoint(px, py, cardinal);
                key_type curr_key = gen.get_key();
                node_type node_n = {curr_key, {$type_namespace::Boundary{}, px, py, 0.0}};
                graph.addNode(node_n);
                //connect to previous node
                graph.addEdge(prev_key, curr_key);
                prev_key = curr_key;
            }

            //complete the loop with the first
            graph.addEdge(prev_key, first_key);

        };

    "
    return model_boundary
end

# C++ support code emitted into main.cpp: running one simulation, and running N independent
# replicates of it as child processes (`run(sim, N, ...)`).
#
# Every replicate is a fresh process of this same executable started as
#   main <settings> --replicate <sim> <index> <seed> <domain_parallel 0|1>
# inside runs/<sim>/run_<index>/ (so its my_results/, trace and listener files cannot collide
# with another replicate's) with FOXFLOW_BASE_DIR set to the directory the program was started
# from, which is where relative inputs (initial states, TorchScript models) are looked up.
const FFLOW_MAIN_RUNTIME = raw"""
#include <cerrno>
#include <cstring>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <string>
#include <thread>
#include <vector>
#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif
extern char **environ;

namespace fflow_run {

struct ChildArgs {
    bool child = false;
    std::string sim;
    int index = 0;
    std::uint32_t seed = 0;
    bool domain_parallel = true;
};

inline ChildArgs parse_args(int argc, char **argv) {
    ChildArgs a;
    for (int i = 2; i + 4 < argc; ++i) {
        if (std::string(argv[i]) == "--replicate") {
            a.child = true;
            a.sim = argv[i + 1];
            a.index = std::atoi(argv[i + 2]);
            a.seed = static_cast<std::uint32_t>(std::strtoul(argv[i + 3], nullptr, 10));
            a.domain_parallel = std::string(argv[i + 4]) != "0";
            break;
        }
    }
    return a;
}

inline std::string self_path(const char *argv0) {
    std::error_code ec;
    auto p = std::filesystem::read_symlink("/proc/self/exe", ec);
    if (!ec) return p.string();
    return std::filesystem::absolute(argv0).string();
}

// Switch the OpenMP geocell decomposition of a run off (one thread) or leave it at the default.
// The previous thread count is restored when the scope ends.
struct DomainScope {
    int saved = 0;
    bool active = false;
    explicit DomainScope(bool domain_parallel) {
#ifdef _OPENMP
        if (!domain_parallel) {
            saved = omp_get_max_threads();
            omp_set_num_threads(1);
            active = true;
        }
#else
        (void)domain_parallel;
#endif
    }
    ~DomainScope() {
#ifdef _OPENMP
        if (active) omp_set_num_threads(saved);
#endif
    }
};

// DomainParallel picks the runner at compile time (see SimulatorInterface): true -> the OpenMP
// geocell domain decomposition, false -> the serial runner.
// listeners = false: the simulator creates no listener files (FOXFLOW_LISTENERS=0 is read by the
// library when it builds its listeners). log = false: std::cout is discarded while it runs.
struct NullBuf : std::streambuf {
    int overflow(int c) override { return c; }
    std::streamsize xsputn(const char *, std::streamsize n) override { return n; }
};

struct RunOptionsScope {
    bool listeners_off, log_off;
    bool had_env = false;
    std::string saved_env;
    NullBuf null_buf;
    std::streambuf *saved_cout = nullptr;
    RunOptionsScope(bool listeners, bool log) : listeners_off(!listeners), log_off(!log) {
        if (listeners_off) {
            if (const char *e = std::getenv("FOXFLOW_LISTENERS")) { had_env = true; saved_env = e; }
            setenv("FOXFLOW_LISTENERS", "0", 1);
        }
        if (log_off) saved_cout = std::cout.rdbuf(&null_buf);
    }
    ~RunOptionsScope() {
        if (log_off) std::cout.rdbuf(saved_cout);
        if (listeners_off) {
            if (had_env) setenv("FOXFLOW_LISTENERS", saved_env.c_str(), 1);
            else unsetenv("FOXFLOW_LISTENERS");
        }
    }
};

template <class ModelT, bool DomainParallel = false, int Dim = 3>
void run_stage(bool listeners = true, bool log = true) {
    RunOptionsScope options(listeners, log);
    DGGML::SimulatorInterface<ModelT, Dim, DomainParallel> simulator;
    ModelT model;
    simulator.setModel(model);
    simulator.simulate();
}

// Number of replicates of `sim` that failed (non-zero exit or could not start). Replicate i runs in
// runs/<dir_name>/run_<i>/ (dir_name is the run(..., name = "...") experiment name, default `sim`).
inline int run_replicates(const std::string &self, const std::string &settings,
                          const std::string &sim, const std::string &dir_name,
                          int n, int jobs, bool domain_parallel,
                          std::uint32_t base_seed, bool listeners = true, bool log = true) {
    namespace fs = std::filesystem;
    const fs::path base = fs::current_path();
    const std::string settings_abs = fs::absolute(settings).string();
    if (jobs < 1) {
        const int hw = static_cast<int>(std::thread::hardware_concurrency());
        jobs = domain_parallel ? 1 : (hw > 0 ? hw : 1);
    }
    if (jobs > n) jobs = n;

    std::cout << "[" << sim << "] " << n << " runs, " << jobs << " at a time, domain parallelism "
              << (domain_parallel ? "on" : "off") << ", seeds " << base_seed << ".."
              << (base_seed + static_cast<std::uint32_t>(n) - 1) << std::endl;

    std::vector<std::string> env_strs;
    for (char **e = environ; *e; ++e) {
        const std::string s(*e);
        if (s.rfind("FOXFLOW_BASE_DIR=", 0) == 0) continue;
        if (!listeners && s.rfind("FOXFLOW_LISTENERS=", 0) == 0) continue;
        if (!domain_parallel && (s.rfind("OMP_NUM_THREADS=", 0) == 0 ||
                                 s.rfind("OPENBLAS_NUM_THREADS=", 0) == 0 ||
                                 s.rfind("MKL_NUM_THREADS=", 0) == 0)) continue;
        env_strs.push_back(s);
    }
    env_strs.push_back("FOXFLOW_BASE_DIR=" + base.string());
    if (!listeners) env_strs.push_back("FOXFLOW_LISTENERS=0");
    if (!domain_parallel) {
        env_strs.push_back("OMP_NUM_THREADS=1");
        env_strs.push_back("OPENBLAS_NUM_THREADS=1");
        env_strs.push_back("MKL_NUM_THREADS=1");
    }
    std::vector<char *> envp;
    for (auto &s : env_strs) envp.push_back(s.data());
    envp.push_back(nullptr);

    auto launch = [&](int idx, pid_t &pid) -> bool {
        const fs::path dir = base / "runs" / dir_name / ("run_" + std::to_string(idx));
        std::error_code ec;
        fs::remove_all(dir, ec);
        fs::create_directories(dir, ec);
        if (ec) {
            std::cerr << "[" << sim << "] run " << idx << ": cannot create " << dir << ": " << ec.message() << std::endl;
            return false;
        }
        const std::string log_path = (dir / "run.log").string();
        const std::string dir_s = dir.string();
        const std::string idx_s = std::to_string(idx);
        const std::string seed_s = std::to_string(base_seed + static_cast<std::uint32_t>(idx));
        std::vector<std::string> args = {self, settings_abs, "--replicate", sim, idx_s, seed_s,
                                         domain_parallel ? "1" : "0"};
        std::vector<char *> argv;
        for (auto &s : args) argv.push_back(s.data());
        argv.push_back(nullptr);

        posix_spawn_file_actions_t fa;
        posix_spawn_file_actions_init(&fa);
        posix_spawn_file_actions_addchdir_np(&fa, dir_s.c_str());
        // Standard output goes to run.log (or is discarded with log = false); standard error always
        // goes to run.log so failures stay diagnosable.
        posix_spawn_file_actions_addopen(&fa, 1, log ? log_path.c_str() : "/dev/null",
                                         O_WRONLY | O_CREAT | O_TRUNC, 0644);
        if (log) posix_spawn_file_actions_adddup2(&fa, 1, 2);
        else posix_spawn_file_actions_addopen(&fa, 2, log_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        const int rc = posix_spawn(&pid, self.c_str(), &fa, nullptr, argv.data(), envp.data());
        posix_spawn_file_actions_destroy(&fa);
        if (rc != 0) {
            std::cerr << "[" << sim << "] run " << idx << ": cannot start " << self << ": "
                      << std::strerror(rc) << std::endl;
            return false;
        }
        std::cout << "[" << sim << "] run " << idx << " started (seed " << seed_s << ") -> runs/"
                  << dir_name << "/run_" << idx << "/" << std::endl;
        return true;
    };

    std::map<pid_t, int> running;
    int next = 0, failed = 0;
    while (next < n || !running.empty()) {
        while (next < n && static_cast<int>(running.size()) < jobs) {
            const int idx = next++;
            pid_t pid = 0;
            if (launch(idx, pid)) running[pid] = idx; else ++failed;
        }
        if (running.empty()) continue;
        int status = 0;
        const pid_t pid = waitpid(-1, &status, 0);
        if (pid < 0) {
            if (errno == EINTR) continue;
            break;
        }
        auto it = running.find(pid);
        if (it == running.end()) continue;
        const int idx = it->second;
        running.erase(it);
        const int code = WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
        if (code == 0) {
            std::cout << "[" << sim << "] run " << idx << " finished" << std::endl;
        } else {
            ++failed;
            std::cerr << "[" << sim << "] run " << idx << " FAILED (exit " << code
                      << "); see runs/" << dir_name << "/run_" << idx << "/run.log" << std::endl;
        }
    }
    return failed;
}

} // namespace fflow_run
"""

function ir_main(name_space, num_stages, function_table=nothing, all_stages=[], measure_specs=[])

    # Check if any model-loaded functions exist in the function_table
    has_models = false
    func_namespace = ""
    if function_table !== nothing && haskey(function_table, "__func_namespace__")
        has_models = true
        func_namespace = function_table["__func_namespace__"]
    end

    ir_header = [
                "#include <iostream>\n",
                "#include <chrono>\n",
                "#include \"DggFactory.hpp\"\n",
                "#include \"model.h\"\n",
                "#include \"functions.h\"\n",
                "#include \"simdjson.h\"\n",
                FFLOW_MAIN_RUNTIME,

                "int main(int argc, char **argv) {\n"
                ]

    ir_model_load = []
    if has_models
        push!(ir_model_load, "\t $(func_namespace)::load_models();\n")
    end

    ir_body = [
               "\t if (argc < 2) {\n",
               "\t\t std::cerr << \"Usage: \" << argv[0] << \" <json_file>\" << std::endl;\n",
               "\t\t return 1;\n\t\t}\n",
               "\t std::string filename = argv[1];\n",
               "\t const fflow_run::ChildArgs replicate = fflow_run::parse_args(argc, argv);\n",
               "\t const std::string self_exe = fflow_run::self_path(argv[0]);\n",
               "\t (void)self_exe;\n",
            ]

    stage_name(ix) = string(all_stages[ix]["name"])
    stage_parallel(stage) = get(stage, "domain_parallel", nothing) === true ? "true" : "false"
    stage_dim(stage) = get(stage, "dim", 3)

    # A replicate child (started by `run(sim, N)`) runs exactly its own simulation, seeded, and exits.
    push!(ir_body, "\n\t // ===== Replicate child: run one simulation and exit =====\n")
    push!(ir_body, "\t if (replicate.child) {\n")
    for stage_ix in 1:num_stages
        get(all_stages[stage_ix], "active", true) || continue
        push!(ir_body, "\t\t if (replicate.sim == \"$(stage_name(stage_ix))\") {\n")
        push!(ir_body, "\t\t\t fflow_run::DomainScope domain_scope(replicate.domain_parallel);\n")
        push!(ir_body, "\t\t\t DGGML::seed_omp_threads(replicate.seed);\n")
        push!(ir_body, "\t\t\t std::cout << \"[$(stage_name(stage_ix))] replicate \" << replicate.index << \", seed \" << replicate.seed" *
                       " << \", domain parallelism \" << (replicate.domain_parallel ? \"on\" : \"off\") << std::endl;\n")
        push!(ir_body, "\t\t\t fflow_run::run_stage<$name_space::Model_$(stage_ix - 1), $(stage_parallel(all_stages[stage_ix])), $(stage_dim(all_stages[stage_ix]))>();\n")
        push!(ir_body, "\t\t\t return 0;\n\t\t }\n")
    end
    push!(ir_body, "\t\t std::cerr << \"unknown simulation '\" << replicate.sim << \"'\" << std::endl;\n")
    push!(ir_body, "\t\t return 2;\n\t }\n")

    # Generate sequential stage execution
    for stage_ix in 0:(num_stages-1)
        stage = all_stages[stage_ix + 1]
        # A Simulation(...) that no run(...) statement names is not executed (it can still be measured).
        get(stage, "active", true) || continue
        model_class = "Model_$stage_ix"
        replicates = get(stage, "replicates", 1)
        domain_parallel = get(stage, "domain_parallel", nothing)
        seed = get(stage, "seed", nothing)
        jobs = get(stage, "jobs", nothing)
        run_name = get(stage, "run_name", nothing)
        push!(ir_body, "\n\t // ===== Stage $stage_ix: $(stage["name"]) =====\n")
        push!(ir_body, "\t {\n")
        if replicates > 1 || run_name !== nothing
            # N independent runs, each in its own process and directory
            # (runs/<name>/run_<i>/, <name> = the run(..., name = "...") experiment name or the simulation).
            push!(ir_body, "\t\t if (fflow_run::run_replicates(self_exe, filename, \"$(stage["name"])\", " *
                           "\"$(run_name === nothing ? stage["name"] : run_name)\", $replicates, " *
                           "$(jobs === nothing ? 0 : jobs), $(stage_parallel(stage)), " *
                           "$(seed === nothing ? 0 : seed)u, $(get(stage, "listeners", true)), " *
                           "$(get(stage, "log", true))) != 0) {\n")
            push!(ir_body, "\t\t\t std::cerr << \"simulation '$(stage["name"])': some runs failed\" << std::endl;\n")
            push!(ir_body, "\t\t\t return 1;\n\t\t }\n")
        else
            domain_parallel === false &&
                push!(ir_body, "\t\t fflow_run::DomainScope domain_scope(false);\n")
            seed === nothing || push!(ir_body, "\t\t DGGML::seed_omp_threads($(seed)u);\n")
            push!(ir_body, "\t\t fflow_run::run_stage<$name_space::$model_class, $(stage_parallel(stage)), $(stage_dim(stage))>(" *
                           "$(get(stage, "listeners", true)), $(get(stage, "log", true)));\n")
        end
        push!(ir_body, "\t }\n")
    end

    # `measure(sim, ..., "obs", ...)`: after every stage has run, evaluate the observables on the
    # saved snapshots of each named simulation; one CSV per measure statement.
    for (k, spec) in enumerate(measure_specs)
        wanted = join(["\"$o\"" for o in spec["observables"]], ", ")
        # The CSV goes next to the runs when every measured simulation belongs to the same named
        # experiment (runs/<name>/measure_<k>.csv); otherwise to my_results/.
        spec_run_names = unique([get(all_stages[findfirst(s -> s["name"] == sim, all_stages)], "run_name", nothing)
                                 for sim in spec["simulations"]])
        csv_dir = (length(spec_run_names) == 1 && spec_run_names[1] !== nothing) ?
                  "runs/$(spec_run_names[1])" : "my_results"
        push!(ir_body, "\n\t // ===== measure #$k =====\n")
        push!(ir_body, "\t {\n")
        push!(ir_body, "\t\t std::filesystem::create_directories(\"$csv_dir\");\n")
        push!(ir_body, "\t\t std::ofstream measure_out(\"$csv_dir/measure_$k.csv\", std::ios::trunc);\n")
        push!(ir_body, "\t\t bool measure_header = false;\n")
        for sim in spec["simulations"]
            stage_ix = findfirst(s -> s["name"] == sim, all_stages)
            sim_run_name = get(all_stages[stage_ix], "run_name", nothing)
            push!(ir_body, "\t\t $name_space::measure_simulation<$name_space::Model_$(stage_ix - 1)>(" *
                           "\"$sim\", std::vector<std::string>{$wanted}, measure_out, measure_header, " *
                           "$(get(all_stages[stage_ix], "replicates", 1)), " *
                           "\"$(sim_run_name === nothing ? "" : sim_run_name)\");\n")
        end
        push!(ir_body, "\t\t std::cout << \"measure #$k written to $csv_dir/measure_$k.csv\" << std::endl;\n")
        push!(ir_body, "\t }\n")
    end

    # ir_show_gamma = [
                     # "\t std::cout << Grammar << std::endl;\n",
                     # "\t model_simulator.get_gamma();\n",
                # ]

    ir_footer = [
               "\treturn 0;\n"
                 "}\n"
     ]

    # check_main = join([ir_header; ir_body; ir_show_gamma; ir_footer])
    check_main = join([ir_header; ir_model_load; ir_body; ir_footer])

    check_main
end

function section_namespace(ast)
    # Safely extract a section's declared namespace (its header name).
    try
        return get_value(ast.name)
    catch
        return nothing
    end
end

function assert_namespace_match(expected, ast, keyword, filename)
    # FoxFlow does not yet support cross-namespace references, so every
    # section must live in the same namespace as the simulation. Fail fast
    # with an actionable message instead of emitting C++ that won't compile.
    actual = section_namespace(ast)
    if actual !== nothing && actual != expected
        throw(ErrorException(
            "Namespace mismatch in '$(filename)': the '$(keyword)' section declares " *
            "namespace '$(actual)', but simulation.fflow declares '$(expected)'.\n" *
            "  FoxFlow does not yet support importing across namespaces, so all " *
            "sections must share one namespace.\n" *
            "  Fix: change the header to '$(keyword) $(expected) {', " *
            "or set 'simulations $(actual) {' in simulation.fflow."
        ))
    end
    return actual
end

# Path of the TFArray runtime header shipped with the generator.
const TF_RUNTIME_SRC = joinpath(@__DIR__, "runtime", TF_RUNTIME_HEADER)

"""
Write a generated C++ file. If it references TFArray<N>, include the runtime
header and copy it into the output directory next to the generated sources.
"""
function write_generated(output_dir, file_name, text)
    if occursin("TFArray<", text) || occursin("tf::", text)
        text = "#include \"$(TF_RUNTIME_HEADER)\"\n" * text
        cp(TF_RUNTIME_SRC, joinpath(output_dir, TF_RUNTIME_HEADER); force=true)
    end
    write_file(joinpath(output_dir, file_name), text)
end

function add_via_subgrammar_stages!(all_stages, sim_table, input_dir)
    # A rule `via g(...)` runs grammar `g` (a `g : Grammar := Grammar(...)` declaration) as a nested
    # simulation. Each such grammar becomes an extra, never-run stage: it gets its rules header and a
    # headless Model_N (see ir_via_subgrammar_model) but no entry in main(). Sub-grammars may
    # themselves contain via rules, so keep scanning until no new grammar shows up.
    scanned = Set{String}()
    queue = String[s["rules"] for s in all_stages]
    added = Set{String}()
    while !isempty(queue)
        rules_file = popfirst!(queue)
        rules_file in scanned && continue
        push!(scanned, rules_file)
        ast_rules = parse_file!(tokenize_file(joinpath(input_dir, rules_file)))[1]
        for r in ast_rules.rules_list
            r.modify_clause isa ViaClauseNode || continue
            gname = get_value(r.modify_clause.grammar)
            gname in added && continue
            g = get(sim_table, gname, nothing)
            (g isa Dict && get(g, "__grammar__", false)) ||
                error("rule '$(get_value(r.name))' in $rules_file: `via $gname(...)` needs a Grammar " *
                      "declaration named '$gname' in the simulations section")
            push!(added, gname)
            stage = new_stage("via_$gname", "default", all_stages[1]["parameters"], g["rules"], g["types"],
                              nothing, nothing, g["observables"], nothing;
                              functions=g["functions"], grammar=gname, active=false)
            stage["via_sub"] = true
            stage["via_grammar"] = gname
            stage["trace_rules"] = String[]
            push!(all_stages, stage)
            push!(queue, g["rules"])
        end
    end
    if any(s -> get(s, "via_sub", false), all_stages) &&
       any(s -> get(s, "active", true) && get(s, "domain_parallel", nothing) === true, all_stages)
        error("via rules run nested simulations and are not supported with domain_parallel = true; " *
              "run the simulation serially")
    end
    return all_stages
end

function do_simulation(input_dir::AbstractString, output_dir::AbstractString)
    """
    Do Simulation — supports multiple sequential RunSimulation stages.

    input_dir  : directory containing the FoxFlow source files
                 (simulation.fflow, functions.fflow, params/types/rules, ...).
    output_dir : directory where the generated C++ files are written.
    """

    sim_table = Dict()
    symbol_tables = OrderedDict()
    function_table = OrderedDict()

    # Ensure the output directory exists.
    mkpath(output_dir)

    # ===== Parse simulation section =====
    tokens_sim = tokenize_file(joinpath(input_dir, "simulation.fflow"))
    ast = parse_file!(tokens_sim)

    # ir_simulation_section! returns the namespace name and a list of ir_run_sim dicts (one per RunSimulation call)
    name_space, all_stages, measure_specs = ir_simulation_section!(ast[1], sim_table)
    global type_namespace = name_space
    add_via_subgrammar_stages!(all_stages, sim_table, input_dir)
    num_stages = length(all_stages)
    println("Simulation namespace: ", name_space)
    println("Found $num_stages simulation stage(s)")

    # ===== Parse functions (shared across stages) =====
    # `SimulationFunctions := load("...")` in a Grammar selects the file; default functions.fflow.
    # The generated functions.h is shared by every stage, so all grammars must agree on it.
    function_files = unique([s["functions"] for s in all_stages if s["functions"] !== nothing])
    length(function_files) > 1 &&
        error("Grammars use different function files ($(join(function_files, ", "))); all simulations of one " *
              "program share a single functions file")
    functions_file = isempty(function_files) ? "functions.fflow" : function_files[1]
    for key in ("types", "parameters")
        files = unique([s[key] for s in all_stages])
        length(files) > 1 &&
            println("Warning: simulations use different $key files ($(join(files, ", "))); only " *
                    "'$(files[1])' (the first simulation's) is used")
    end
    # TODO: If functions.fflow is missing just make it empty.
    tokens_funct = tokenize_file(joinpath(input_dir, functions_file))
    funct_ast = parse_file!(tokens_funct)
    ir_functions = ir_function_section(funct_ast[1], function_table)

    propensity_table["function_table"] = function_table

    write_generated(output_dir, "functions.h", ir_functions)

    # ===== Parse params (shared — use from first stage) =====
    params_file = all_stages[1]["parameters"]
    tokens_params = tokenize_file(joinpath(input_dir, params_file))
    ast_params = parse_file!(tokens_params)
    assert_namespace_match(name_space, ast_params[1], "parameters", params_file)

    println("Generating Params")
    generated_params = ir_parameter_section(ast_params[1], propensity_table)
    write_file(joinpath(output_dir, "parameters.h"), generated_params)

    # ===== Parse types (shared — use from first stage) =====
    types_file = all_stages[1]["types"]
    tokens_types = tokenize_file(joinpath(input_dir, types_file))
    ast_types = parse_file!(tokens_types)
    assert_namespace_match(name_space, ast_types[1], "types", types_file)

    println("Generating Types")
    generated_types = ir_types_section(ast_types[1], symbol_tables)
    write_generated(output_dir, "types.h", generated_types)

    # ===== Per-stage: parse rules, generate rules_N.h, collect rules_tables =====
    # We collect the rules_table for each stage so the model generator
    # can register only that stage's rules in its Model_N class.
    stage_rules_tables = []
    all_rules_includes = []
    rules_file_first_stage = Dict{String, Int}()  # rules file => first stage that generated it
    rules_file_rule_names = Dict{String, Vector{String}}()

    # `trace(sim, "rule", ...)` must name rules that exist in the simulation's rules file.
    function check_trace_rules(stage_info, rules_file, defined_rules)
        for traced in get(stage_info, "trace_rules", String[])
            traced == "*" && continue
            if !(traced in defined_rules)
                error("trace($(stage_info["name"]), \"$traced\"): no rule named '$traced' in $rules_file " *
                      "(rules: $(join(defined_rules, ", ")))")
            end
        end
    end

    for (stage_ix, stage_info) in enumerate(all_stages)
        stage_idx = stage_ix - 1  # 0-based for file naming

        # Reset the global rules_table for this stage
        global rules_table = Dict()
        global propensity_table
        # (propensity_table retains function_table from above)

        rules_file = stage_info["rules"]

        # Several simulations may share one rules file (e.g. the same Grammar run twice with
        # different parameters): generate it once and let them share the rules header, so the
        # same rule functions are not defined twice.
        if haskey(rules_file_first_stage, rules_file)
            first_ix = rules_file_first_stage[rules_file]
            println("Stage $stage_idx: reusing rules from stage $(first_ix - 1) ($rules_file)")
            push!(stage_rules_tables, stage_rules_tables[first_ix])
            push!(all_rules_includes, all_rules_includes[first_ix])
            check_trace_rules(stage_info, rules_file, rules_file_rule_names[rules_file])
            continue
        end
        rules_file_first_stage[rules_file] = stage_ix
        println("Stage $stage_idx: Generating Rules from $rules_file")

        tokens_rules = tokenize_file(joinpath(input_dir, rules_file))
        ast_rules = parse_file!(tokens_rules)[1]
        assert_namespace_match(name_space, ast_rules, "rules", rules_file)

        # `trace(sim, "rule", ...)` must name rules that exist in this stage's rules file.
        defined_rules = [get_value(r.name) for r in ast_rules.rules_list]
        rules_file_rule_names[rules_file] = defined_rules
        check_trace_rules(stage_info, rules_file, defined_rules)

        ir_rules_code = ir_rules_section!(ast_rules,
                                          rules_table, symbol_tables,
                                          propensity_table,
                                          type_namespace;
                                          stage_index=stage_idx)

        rules_filename = "rules_$stage_idx.h"
        write_generated(output_dir, rules_filename, ir_rules_code)

        # Save a snapshot of this stage's rules_table
        push!(stage_rules_tables, deepcopy(rules_table))
        push!(all_rules_includes, rules_filename)
    end

    # ===== Parse observables (optional — per stage via RunSimulation, or auto-detected) =====
    observable_section = nothing
    obs_files = unique([s["observables"] for s in all_stages if s["observables"] !== nothing])
    length(obs_files) > 1 &&
        println("Warning: simulations use different observables files ($(join(obs_files, ", "))); only " *
                "'$(obs_files[1])' is used")
    obs_file_from_stage = isempty(obs_files) ? nothing : obs_files[1]
    obs_file = obs_file_from_stage !== nothing ? joinpath(input_dir, obs_file_from_stage) :
                   joinpath(input_dir, "observables.fflow")
    if isfile(obs_file)
        tokens_obs = tokenize_file(obs_file)
        ast_obs = parse_file!(tokens_obs)
        if !isempty(ast_obs)
            observable_section = ast_obs[1]
            println("Loaded observables section: $(get_value(observable_section.name))")
        end
    else
        println("No observables file found — tensor attributes will be skipped in VTK output")
    end

    # ===== Global observables: each is a hidden rule `obs_<name>` whose propensity is the =====
    # per-match value; measure(...) reduces it over all matches of each checkpointed state.
    model_includes = unique(all_rules_includes)
    # They are only generated when a measure(...) statement uses them.
    if !isempty(measure_specs) && observable_section !== nothing &&
       !isempty(observable_section.global_observables)
        assert_namespace_match(name_space, observable_section, "observables", "observables.fflow")
        global rules_table = Dict()
        obs_rules_ast = RuleSectionNode(observable_section.name,
                                        [o.rule for o in observable_section.global_observables])
        obs_code = ir_rules_section!(obs_rules_ast, rules_table, symbol_tables,
                                     propensity_table, type_namespace;
                                     stage_index=900)
        write_generated(output_dir, "observable_rules.h", obs_code)
        push!(model_includes, "observable_rules.h")
        println("Generated $(length(observable_section.global_observables)) global observable(s): " *
                join([get_value(o.name) for o in observable_section.global_observables], ", "))
    end

    # ===== measure(...) statements need global observables, and must name existing ones =====
    if !isempty(measure_specs)
        known_obs = observable_section === nothing ? String[] :
                    String[get_value(o.name) for o in observable_section.global_observables]
        isempty(known_obs) &&
            error("measure(...) needs global observables, but no `name : Observable := ...` is defined in the observables file")
        for spec in measure_specs, o in spec["observables"]
            o in known_obs || error("measure(...): no observable named '$o' (observables: $(join(known_obs, ", ")))")
        end
    end

    # ===== Generate Model (one Model_N class per stage) =====
    println("Generating Model")
    ir_models = ir_models_section_multistage(all_stages, name_space, symbol_tables,
                                             stage_rules_tables, model_includes;
                                             observable_section=observable_section,
                                             with_global_observables=!isempty(measure_specs))
    write_generated(output_dir, "model.h", ir_models)

    # ===== Grammar Entry Point =====
    println("Generating Main")
    main_ir = ir_main(name_space, num_stages, function_table, all_stages, measure_specs)
    write_file(joinpath(output_dir, "main.cpp"), main_ir)

    # ===== Rule-fire tracing: record the trace(...) statements for `run`/`trace` =====
    trace_entries = []
    for (stage_ix, stage_info) in enumerate(all_stages)
        traced_rules = get(stage_info, "trace_rules", String[])
        isempty(traced_rules) && continue
        sim_name = stage_info["name"]
        push!(trace_entries, OrderedDict(
            "simulation" => sim_name,
            "stage" => stage_ix - 1,
            "rules" => traced_rules,
            "rules_file" => abspath(joinpath(input_dir, stage_info["rules"])),
            "trace_file" => "trace_$(sim_name).jsonl",
        ))
    end
    TraceViewer.write_manifest(output_dir; input_dir=input_dir,
                               types_header=joinpath(output_dir, "types.h"), traces=trace_entries)

    println("Done with IR Generation")
end

function print_usage()
    println("""
    FoxFlow — FoxFlow-to-C++ compiler driver

    Usage:
      julia ir.jl <command> <input_dir> [output_dir] [options]

    Commands:
      gen      Generate C++ sources from FoxFlow files (no compilation).
      build    Generate, then configure & compile with CMake.
      run      Generate, compile, then execute the built model.
      watch    Keep a ParaView .pvd collection in sync with a results dir.
      trace    Render the rule-fire traces of a finished run (see trace(...) below).
      help     Show this message.

    (If no command is given, 'gen' is assumed for backward compatibility.)

    Arguments:
      input_dir    Directory with FoxFlow sources (simulation.fflow, ...).
      output_dir   Where generated C++ is written (default: <input_dir>/generated).

    Options (used by 'build' and 'run'):
      --project <dir>    CMake project directory (holds the top CMakeLists.txt).
                         Default: output_dir (a self-contained project is
                         generated there unless --no-cmake is given).
      --build <dir>      Out-of-source build directory (default: <project>/build).
      --target <name>    CMake target to build/run (default: main).
      --sundials <dir>   Path passed as -DSUNDIALS_DIR
                         (or set the FOXFLOW_SUNDIALS_DIR env var).
      --dggml <dir>      FoxFlowDGGML library root baked into the generated
                         CMakeLists.txt (or set the FOXFLOW_DGGML_DIR env var).
      --build-type <t>   CMake build type (Debug, Release, RelWithDebInfo, ...).
                         Defaults to Release (Debug when --gdb/--lldb is used).
      --gdb              (run only) Launch the built model under gdb (implies a
                         Debug build). Type `run` at the gdb prompt to start.
      --lldb             (run only) Same as --gdb but using lldb.
      --no-cmake         Do not emit a self-contained CMakeLists.txt/settings.json
                         (use with --project to build against an existing project).
      --watch            (run only) Launch the sim, then keep a ParaView .pvd
                         collection in <build>/my_results/simulation.pvd in sync
                         with the real simulation time until the run finishes.
      --                 Everything after is forwarded to the executable (run).

    Rule-fire tracing:
      Put trace(<simulation>, "rule", ...) in the simulations section of simulation.fflow
      ("*" traces every rule). `run` renders trace_<simulation>.html next to the executable
      when the run ends; `trace` renders it again with filters (see `trace --help`).

    Examples:
      julia ir.jl gen   ../tests/microtubules
      julia ir.jl build ../tests/microtubules out --sundials /opt/sundials
      julia ir.jl run   ../tests/microtubules out
      julia ir.jl run   ../tests/microtubules out --gdb
    """)
end

function main(args)
    if isempty(args) || args[1] in ("help", "-h", "--help")
        print_usage()
        return 0
    end

    # `watch` has its own (results-dir based) argument shape; delegate directly.
    if args[1] == "watch"
        return PvdWatcher.run_cli(collect(args[2:end]))
    end

    # `trace` renders traces recorded by an earlier run; it does not regenerate or build.
    if args[1] == "trace"
        return TraceViewer.trace_main(collect(args[2:end]))
    end

    commands = ("gen", "build", "run")
    if args[1] in commands
        cmd = args[1]
        rest = collect(args[2:end])
    else
        # Backward compatible: no subcommand ⇒ generate only.
        cmd = "gen"
        rest = collect(args)
    end

    # Split off executable args after a lone "--".
    exec_args = String[]
    sep = findfirst(==("--"), rest)
    if sep !== nothing
        exec_args = collect(rest[sep+1:end])
        rest = rest[1:sep-1]
    end

    # Parse options and positional arguments.
    project_dir = nothing
    build_dir = nothing
    target = "main"
    sundials_dir = get(ENV, "FOXFLOW_SUNDIALS_DIR", "")
    dggml_dir = get(ENV, "FOXFLOW_DGGML_DIR", "")
    emit_cmake = true
    do_watch = false
    debugger = ""
    build_type = "Release"
    positionals = String[]
    i = 1
    while i <= length(rest)
        a = rest[i]
        if a == "--project"
            project_dir = rest[i+1]; i += 2
        elseif a == "--build"
            build_dir = rest[i+1]; i += 2
        elseif a == "--target"
            target = rest[i+1]; i += 2
        elseif a == "--sundials"
            sundials_dir = rest[i+1]; i += 2
        elseif a == "--dggml"
            dggml_dir = rest[i+1]; i += 2
        elseif a == "--build-type"
            build_type = rest[i+1]; i += 2
        elseif a == "--gdb"
            debugger = "gdb"; i += 1
        elseif a == "--lldb"
            debugger = "lldb"; i += 1
        elseif a == "--no-cmake"
            emit_cmake = false; i += 1
        elseif a == "--watch"
            do_watch = true; i += 1
        elseif startswith(a, "--")
            println("Unknown option: $a")
            print_usage()
            return 1
        else
            push!(positionals, a); i += 1
        end
    end

    # Debugging implies a build with symbols, and can't run under a live
    # .pvd watcher (gdb owns the terminal). Default to a Debug build so gdb
    # has full symbol info unless the user picked an explicit build type.
    if !isempty(debugger)
        do_watch = false
        isempty(build_type) && (build_type = "Debug")
    end

    if isempty(positionals)
        println("Error: missing <input_dir>.")
        print_usage()
        return 1
    end
    input_dir = positionals[1]
    output_dir = length(positionals) >= 2 ? positionals[2] : joinpath(input_dir, "generated")

    if !isdir(input_dir)
        println("Error: input directory does not exist: $input_dir")
        return 1
    end

    println("Command:    $cmd")
    println("Input dir:  $input_dir")
    println("Output dir: $output_dir")

    # ---- 1. Code generation (all commands) ----
    do_simulation(input_dir, output_dir)

    # ---- 1b. Emit a self-contained CMake project into the output dir ----
    if emit_cmake
        dggml = isempty(dggml_dir) ? Backend.default_dggml_dir() : dggml_dir
        Backend.write_project_files(output_dir; dggml_dir=dggml, target=target)
    end

    cmd == "gen" && return 0

    # ---- 2. Locate the CMake project ----
    if project_dir === nothing
        parent = dirname(abspath(output_dir))
        if isfile(joinpath(output_dir, "CMakeLists.txt"))
            project_dir = output_dir
        elseif isfile(joinpath(parent, "CMakeLists.txt"))
            project_dir = parent
        else
            println("Error: could not locate a CMakeLists.txt for the build.")
            println("  Looked in: $output_dir and $parent")
            println("  Pass --project <dir> to point at the CMake project root.")
            return 1
        end
    end
    build_dir === nothing && (build_dir = joinpath(project_dir, "build"))

    # ---- 3. Build ----
    Backend.build_project(project_dir; build_dir=build_dir, target=target,
                          sundials_dir=sundials_dir, build_type=build_type)

    cmd == "build" && return 0

    # ---- 4. Run ----
    exe = Backend.find_executable(build_dir, target)
    if exe === nothing
        println("Error: could not find built executable '$target' under $build_dir")
        return 1
    end
    # The generated model requires a JSON settings file as argv[1].
    isempty(exec_args) && (exec_args = ["settings.json"])

    if !isempty(debugger)
        Backend.run_executable(exe; args=exec_args, debugger=debugger)
        return 0
    end

    if !do_watch
        Backend.run_executable(exe; args=exec_args)
        TraceViewer.render_manifest(output_dir, dirname(exe))
        return 0
    end

    # ---- 4b. Run + live .pvd watcher ----
    # The model writes VTK frames into <exe dir>/my_results (wiped at step 0).
    run_dir = dirname(exe)
    results_dir = joinpath(run_dir, "my_results")
    pvd_path = joinpath(results_dir, "simulation.pvd")
    println("[watch] Results dir: $results_dir")
    println("[watch] Open in ParaView: $pvd_path")

    proc = Backend.run_executable(exe; args=exec_args, wait=false)
    # Watch until the simulation process exits, then flush a final .pvd.
    PvdWatcher.watch_pvd(results_dir; stop = () -> !process_running(proc))
    wait(proc)
    TraceViewer.render_manifest(output_dir, run_dir)
    return 0
end

main(ARGS)
