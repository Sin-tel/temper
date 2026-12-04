import traceback
import flask as f
import os
import hmac
import hashlib

# workaround for git import errors
os.environ["GIT_PYTHON_REFRESH"] = "quiet"
os.environ["GIT_PYTHON_GIT_EXECUTABLE"] = "/usr/bin/git"
import git
from timeout import time_limit, TimeoutException
from info import *
from search import temperament_search

# from werkzeug.middleware.profiler import ProfilerMiddleware


app = f.Flask(__name__)
# app.wsgi_app = ProfilerMiddleware(app.wsgi_app)


@app.route("/index")
@app.route("/")
def index():
    if f.request.method == "GET":
        args = f.request.args
        return f.render_template("./temper.jinja", args=args)
    return f.render_template("./temper.jinja")


@app.route("/search", methods=["GET"])
def search():
    if f.request.method == "GET":
        args = f.request.args.to_dict()
        if len(args) == 0:
            return f.render_template("./search.jinja")

        for k in list(args.keys()):
            if args[k] == "" or args[k].isspace():
                del args[k]

        try:
            with time_limit(5):
                res = temperament_search(args)
        except TimeoutException as e:
            raise TimeoutException("Calculation took too long!") from e
        except Exception:
            res = {}
            res["error"] = "<pre>" + traceback.format_exc() + "</pre>"

        if f.request.headers.get("X-Requested-With") == "XMLHttpRequest":
            return f.render_template("./search_results.jinja", res=res)

        # Otherwise return the full page
        return f.render_template("./search.jinja", args=args, res=res)

    raise ValueError("nothing submitted")


@app.route("/result", methods=["GET"])
def result():
    if f.request.method == "GET":
        args = f.request.args

        args = args.to_dict()
        for k in list(args.keys()):
            if args[k] == "" or args[k].isspace():
                del args[k]

        args["tenney"] = "tenney" in args

        if "subgroup" in args:
            basis, s_expanded = parse_subgroup(args["subgroup"])
        else:
            # infer basis from commas
            assert (
                "submit_comma" in args and "commas" in args
            ), "subgroup can only be inferred from commas"
            s_expanded = p_limit(97)
            basis = np.eye(len(s_expanded), dtype=np.int64)
            commas = parse_intervals(args["commas"], basis, s_expanded)
            assert len(commas) > 0, "need at least one comma"

            commas = np.hstack(commas)
            subset = [not np.all(k == 0) for k in commas]
            s_expanded = [prime for (prime, s) in zip(s_expanded, subset) if s]
            basis = np.eye(len(s_expanded), dtype=np.int64)

        if "submit_edo" in args:
            assert "edos" in args, "no edos entered"
            T, T_expanded = from_edos(args["edos"], basis, s_expanded)
        elif "submit_comma" in args:
            assert "commas" in args, "no commas entered"
            T, T_expanded = from_commas(args["commas"], basis, s_expanded)
        else:
            raise ValueError("nothing submitted")

        try:
            with time_limit(5):
                html_info = info(T, basis, T_expanded, s_expanded, args)
        except TimeoutException as e:
            raise TimeoutException("Calculation took too long!") from e

        return f.render_template("./result.jinja", res=html_info, args=f.request.args)
    raise ValueError("nothing submitted")


@app.route("/update", methods=["POST"])
def update():
    if f.request.method == "POST":
        # verify GitHub webhook signature
        secret = os.environ.get("WEBHOOK_SECRET")
        if not secret:
            return "webhook secret not configured", 500
        expected = (
            "sha256="
            + hmac.new(secret.encode(), f.request.get_data(), hashlib.sha256).hexdigest()
        )
        signature = f.request.headers.get("X-Hub-Signature-256", "")
        if not hmac.compare_digest(expected, signature):
            return "", 403

        wd = os.getcwd()
        if wd.endswith("temper"):
            repo = git.Repo(".")
        else:
            repo = git.Repo("./temper")

        origin = repo.remotes.origin
        if not "main" in repo.heads:
            repo.create_head("main", origin.refs.main)
        repo.heads.main.set_tracking_branch(origin.refs.main).checkout()
        origin.pull()
        return "", 200
    return "", 400


ROBOTS_TXT = """\
User-agent: *
Disallow: /result
Disallow: /search?
Disallow: /update
Disallow: /test
"""


@app.route("/robots.txt")
def robots():
    return f.Response(ROBOTS_TXT, mimetype="text/plain")


@app.route("/xen")
def xen():
    return '<img src="static/xen.png" width="550">'


@app.route("/test")
def test():
    return "hey6"


@app.errorhandler(500)
def internal_error(_):
    print("500 error caught")
    return "<pre>" + traceback.format_exc() + "</pre>", 500


if __name__ == "__main__":
    # app.run(host="127.0.0.1", debug=True)
    app.run(debug=True)

    # app.run(debug=True, threaded=True)
    # app.run(threaded=True)
