use std::convert::Infallible;
use std::io;
use std::net::{Ipv4Addr, SocketAddr};
use std::sync::Arc;
use std::thread::JoinHandle;

use http_body_util::{BodyExt as _, Full};
use hyper::header::{AUTHORIZATION, WWW_AUTHENTICATE};
use hyper::{HeaderMap, Response, StatusCode};
use hyper_util::rt::TokioIo;
use rmcp::transport::streamable_http_server::session::local::LocalSessionManager;
use rmcp::transport::streamable_http_server::{StreamableHttpServerConfig, StreamableHttpService};
use subtle::ConstantTimeEq as _;
use tokio::net::TcpListener;
use tokio_util::sync::CancellationToken;

use crate::mcp::Server;

/// A server at `http://127.0.0.1:<port>/`, which ends when this is dropped.
#[derive(Debug)]
pub struct Http {
    port: u16,
    token: String,
    cancel: CancellationToken,
    thread: Option<JoinHandle<()>>,
}

/// 256 random bits in hexadecimal.
pub fn new_token() -> io::Result<String> {
    let mut bytes = [0; 32];
    getrandom::fill(&mut bytes).map_err(io::Error::other)?;
    Ok(bytes.map(|byte| format!("{byte:02x}")).concat())
}

impl Http {
    /// Port 0 takes a free one. A client sends `Authorization: Bearer <token>` with every
    /// request. A web page can only be one that this port served, or one of `origins`, such as
    /// `http://localhost:6274`.
    pub fn start(server: Server, port: u16, token: String, origins: &[String]) -> io::Result<Self> {
        if token.is_empty() {
            return Err(io::Error::other("the token is empty"));
        }
        let listener = std::net::TcpListener::bind(SocketAddr::from((Ipv4Addr::LOCALHOST, port)))?;
        listener.set_nonblocking(true)?;
        let port = listener.local_addr()?.port();
        let cancel = CancellationToken::new();
        let own = ["127.0.0.1", "localhost"].map(|host| format!("http://{host}:{port}"));
        let config = StreamableHttpServerConfig::default()
            .with_allowed_origins(own.into_iter().chain(origins.iter().cloned()))
            .with_cancellation_token(cancel.clone());
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(2)
            .enable_all()
            .build()?;
        let mut sessions = LocalSessionManager::default();
        sessions.session_config.keep_alive = None;
        let service =
            StreamableHttpService::new(move || Ok(server.for_client()), Arc::new(sessions), config);
        let (stop, secret) = (cancel.clone(), Arc::<str>::from(token.as_str()));
        let work = move || {
            if let Err(error) = runtime.block_on(serve(listener, service, secret, stop)) {
                eprintln!("MCP server: {error}");
            }
            // A fit in a blocking call would otherwise hold up the end.
            runtime.shutdown_background();
        };
        let thread = std::thread::Builder::new().name("mcp-server".into());
        Ok(Self {
            port,
            token,
            cancel,
            thread: Some(thread.spawn(work)?),
        })
    }

    #[must_use]
    pub fn port(&self) -> u16 {
        self.port
    }

    #[must_use]
    pub fn token(&self) -> &str {
        &self.token
    }

    /// Returns when the server has ended.
    pub fn wait(mut self) {
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

impl Drop for Http {
    fn drop(&mut self) {
        self.cancel.cancel();
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

fn authorized(headers: &HeaderMap, token: &str) -> bool {
    let mut given = headers.get_all(AUTHORIZATION).iter();
    let (Some(value), None) = (given.next(), given.next()) else {
        return false;
    };
    let Some((scheme, value)) = value.to_str().ok().and_then(|text| text.split_once(' ')) else {
        return false;
    };
    scheme.eq_ignore_ascii_case("bearer") && bool::from(value.as_bytes().ct_eq(token.as_bytes()))
}

async fn serve(
    listener: std::net::TcpListener,
    service: StreamableHttpService<Server, LocalSessionManager>,
    token: Arc<str>,
    cancel: CancellationToken,
) -> io::Result<()> {
    let listener = TcpListener::from_std(listener)?;
    loop {
        let stream = tokio::select! {
            () = cancel.cancelled() => return Ok(()),
            accepted = listener.accept() => match accepted {
                Ok((stream, _)) => stream,
                Err(_) => {
                    // Such as too many open files, which passes.
                    tokio::time::sleep(std::time::Duration::from_millis(100)).await;
                    continue;
                }
            },
        };
        let (service, token) = (service.clone(), Arc::clone(&token));
        let answer = hyper::service::service_fn(move |request: hyper::Request<_>| {
            let (service, token) = (service.clone(), Arc::clone(&token));
            async move {
                Ok::<_, Infallible>(if authorized(request.headers(), &token) {
                    service.handle(request).await
                } else {
                    let mut refused = Response::new(Full::from("missing or wrong token\n").boxed());
                    *refused.status_mut() = StatusCode::UNAUTHORIZED;
                    let scheme = hyper::header::HeaderValue::from_static("Bearer");
                    refused.headers_mut().insert(WWW_AUTHENTICATE, scheme);
                    refused
                })
            }
        });
        let stop = cancel.clone();
        tokio::spawn(async move {
            let connection = hyper::server::conn::http1::Builder::new()
                .serve_connection(TokioIo::new(stream), answer);
            tokio::select! {
                () = stop.cancelled() => {}
                // A client that breaks off is no concern of the others.
                _ = connection => {}
            }
        });
    }
}
